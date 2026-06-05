# -*- coding: utf-8 -*-
"""
Author: Evan Boretz
File: dNSDI_GEE.py

Computes dNDSI (delta Normalized Difference Snow Index) for the
Three Sisters Wilderness using GEE's built-in Landsat catalog.

Fixes applied vs previous version:
  - Removed manual boundary reprojection (GEE handles this internally)
  - Removed .buffer(10) which was corrupting the geometry
  - Removed redundant double-clipping on reclass and dndsi
  - Single .clip(boundary) applied cleanly at each stage
"""

# Authenticate once (run this line manually the first time, then comment out)
# import ee; ee.Authenticate()

import ee
import geemap
import pandas as pd
import rasterio
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import requests

# ---------------------------------------------------------------------------
# 0. Initialise Earth Engine
# ---------------------------------------------------------------------------
ee.Initialize(project='dndsi-api')
print("Earth Engine initialised.")

# ---------------------------------------------------------------------------
# 1. Configuration
# ---------------------------------------------------------------------------
ASSET_BOUNDARY  = "projects/dndsi-api/assets/ThreeSistersWild"

SEASON_START    = "04-01"   # April 1
SEASON_END      = "04-30"   # April 30

YEAR_1          = "2025"
YEAR_2          = "2026"

MAX_CLOUD_COVER = 15

EXPORT_CRS      = "EPSG:32610"   # UTM Zone 10N — Oregon Cascades

OUTPUT_TIF      = r"C:\Users\Evan\Documents\Personal\proj\dNDSI_API\output_tif\dndsi_export.tif"

# ---------------------------------------------------------------------------
# 2. Load boundary
#    GEE reprojects internally — do NOT manually transform the FeatureCollection
#    or call .buffer() here, as both can silently corrupt the geometry.
# ---------------------------------------------------------------------------
boundary = ee.FeatureCollection(ASSET_BOUNDARY)
region   = boundary.geometry()   # used for reduceRegion and exports
print("Boundary loaded.")

# ---------------------------------------------------------------------------
# 3. Find least-cloudy Landsat 8 or 9 scene per year
# ---------------------------------------------------------------------------
def get_best_mosaic(year: str) -> ee.Image:
    """Mosaic all qualifying scenes for the season, least-cloudy on top."""
    date_start = f"{year}-{SEASON_START}"
    date_end   = f"{year}-{SEASON_END}"

    collection = (
        ee.ImageCollection("LANDSAT/LC08/C02/T1_L2")
        .merge(ee.ImageCollection("LANDSAT/LC09/C02/T1_L2"))
        .filterBounds(region)
        .filterDate(date_start, date_end)
        .filter(ee.Filter.lt("CLOUD_COVER", MAX_CLOUD_COVER))
        .sort("CLOUD_COVER")   # least cloudy scenes composite on top
    )


    count = collection.size().getInfo()
    if count == 0:
        raise RuntimeError(
            f"No scenes found for {year} ({date_start} → {date_end}) "
            f"with cloud cover < {MAX_CLOUD_COVER}%. "
            "Try widening SEASON_START/SEASON_END or raising MAX_CLOUD_COVER."
        )

    print(f"  {year}: {count} qualifying scene(s) found, mosaicking…")
    return collection.mosaic().clip(boundary)

scene_1 = get_best_mosaic(YEAR_1)
scene_2 = get_best_mosaic(YEAR_2)

# ---------------------------------------------------------------------------
# 4. Apply Landsat Collection 2 L2 scale factors
#    SR = DN * 0.0000275 - 0.2   [USGS C2 product guide]
# ---------------------------------------------------------------------------
def apply_scale(image: ee.Image) -> ee.Image:
    optical = image.select("SR_B.").multiply(0.0000275).add(-0.2)
    return image.addBands(optical, overwrite=True)

scene_1 = apply_scale(scene_1)
scene_2 = apply_scale(scene_2)
print("Scale factors applied.")

# ---------------------------------------------------------------------------
# 5. Extract Green (SR_B3) and SWIR (SR_B6) bands
# ---------------------------------------------------------------------------
grn_1  = scene_1.select("SR_B3").rename("Green")
swir_1 = scene_1.select("SR_B6").rename("SWIR")
grn_2  = scene_2.select("SR_B3").rename("Green")
swir_2 = scene_2.select("SR_B6").rename("SWIR")
print("Green (SR_B3) and SWIR (SR_B6) bands extracted for both years.")

# ---------------------------------------------------------------------------
# 6. Calculate NDSI per year
#    NDSI = (Green - SWIR) / (Green + SWIR)
# ---------------------------------------------------------------------------
ndsi_1 = grn_1.subtract(swir_1).divide(grn_1.add(swir_1)).rename(f"NDSI_{YEAR_1}")
ndsi_2 = grn_2.subtract(swir_2).divide(grn_2.add(swir_2)).rename(f"NDSI_{YEAR_2}")
print(f"NDSI calculated for {YEAR_1} and {YEAR_2}.")

# ---------------------------------------------------------------------------
# 7. Calculate dNDSI (Year 2 - Year 1)
# ---------------------------------------------------------------------------
dndsi = ndsi_2.subtract(ndsi_1).rename("dNDSI")
print(f"dNDSI ({YEAR_2} - {YEAR_1}) calculated.")

# ---------------------------------------------------------------------------
# 8. Reclassify dNDSI — single clip here, not repeated
#    1 → Snow Loss    (dNDSI < -0.05)
#    2 → No Change    (-0.05 ≤ dNDSI ≤ 0.05)
#    3 → Snow Gain    (dNDSI > 0.05)
# ---------------------------------------------------------------------------
reclass = (
    ee.Image(2)
    .where(dndsi.lt(-0.05), ee.Image(1))
    .where(dndsi.gt(0.05),  ee.Image(3))
    .rename("dNDSI_reclass")
    .clip(boundary)
    .toInt()
)
print("dNDSI reclassified: 1=Loss, 2=NoChange, 3=Gain.")

# ---------------------------------------------------------------------------
# 9. Calculate area per class (m² → hectares)
# ---------------------------------------------------------------------------
pixel_area = ee.Image.pixelArea()

def class_area_ha(class_val: int) -> float:
    area_image = pixel_area.updateMask(reclass.eq(class_val))
    result = area_image.reduceRegion(
        reducer    = ee.Reducer.sum(),
        geometry   = region,
        scale      = 30,
        maxPixels  = 1e13,
        bestEffort = True     # prevents timeout on large regions
    )
    m2 = result.getInfo().get("area", 0.0)
    return m2 / 10_000

print("Calculating class areas (querying GEE — may take a moment)…")
loss_ha      = class_area_ha(1)
no_change_ha = class_area_ha(2)
gain_ha      = class_area_ha(3)
total_ha     = loss_ha + no_change_ha + gain_ha

# ---------------------------------------------------------------------------
# 10. Summary table
# ---------------------------------------------------------------------------
summary = pd.DataFrame({
    "Class":     ["Snow Loss",  "No Change",   "Snow Gain"],
    "Value":     [1,            2,             3],
    "Area_ha":   [loss_ha,      no_change_ha,  gain_ha],
    "Pct_Total": [
        round(loss_ha      / total_ha * 100, 2) if total_ha else 0,
        round(no_change_ha / total_ha * 100, 2) if total_ha else 0,
        round(gain_ha      / total_ha * 100, 2) if total_ha else 0,
    ],
})

print("\ndNDSI Area Summary")
print("=" * 52)
print(summary.to_string(index=False))
print(f"\nTotal assessed area: {total_ha:,.1f} ha")
print("=" * 52)

summary.to_csv("dNDSI_area_table.csv", index=False)
print("Area table saved → dNDSI_area_table.csv")

# ---------------------------------------------------------------------------
# 11. Export dNDSI visualisation as GeoTIFF
# ---------------------------------------------------------------------------
vis_dndsi = dndsi.visualize(
    min=-0.5,
    max=0.5,
    palette=["red", "white", "blue"]
)

# Generate a direct download URL from GEE instead of using geemap
url = vis_dndsi.getDownloadURL({
    "scale": 30,
    "region": region,
    "format": "GEO_TIFF",
    "crs": EXPORT_CRS,
})

print("Downloading dNDSI GeoTIFF...")
response = requests.get(url, stream=True)
with open(OUTPUT_TIF, "wb") as f:
    for chunk in response.iter_content(chunk_size=8192):
        f.write(chunk)
print(f"Exported dNDSI map → {OUTPUT_TIF}")


# ---------------------------------------------------------------------------
# 12. Create legend map from exported GeoTIFF
#    This step is separate from the GEE export to ensure the legend is cleanly rendered without GEE's default UI elements.
# ---------------------------------------------------------------------------   
tif_path = OUTPUT_TIF
png_path = OUTPUT_TIF.replace(".tif", "_legend.png")

with rasterio.open(tif_path) as src:
    r = src.read(1).astype(float)
    g = src.read(2).astype(float)
    b = src.read(3).astype(float)
    nodata = src.nodata if src.nodata is not None else 0

    # Build RGBA — mask nodata pixels as transparent
    mask = (r == nodata) & (g == nodata) & (b == nodata)
    rgba = np.stack([r, g, b, np.where(mask, 0, 255)], axis=-1).astype(np.uint8)

fig, ax = plt.subplots(figsize=(10, 8))
ax.imshow(rgba)
ax.axis("off")

# Title with Greek delta symbol
ax.set_title(
    "\u03b4NDSI \u2014 Three Sisters Wilderness \u2014 April 2026",
    fontsize=14,
    fontweight="bold",
    pad=12
)

# Legend
legend_patches = [
    mpatches.Patch(color=(1.0, 0.0, 0.0), label="Snow Loss"),
    mpatches.Patch(color=(1.0, 1.0, 1.0), label="No Change"),
    mpatches.Patch(color=(0.0, 0.0, 1.0), label="Snow Gain"),
]
ax.legend(
    handles=legend_patches,
    loc="lower right",
    framealpha=0.8,
    fontsize=11,
    title="dNDSI Class",
    title_fontsize=11
)

plt.tight_layout()
plt.savefig(png_path, dpi=150, bbox_inches="tight", facecolor="black")
plt.close()
print(f"Legend map saved → {png_path}")

print("\nAll processes completed successfully.")
