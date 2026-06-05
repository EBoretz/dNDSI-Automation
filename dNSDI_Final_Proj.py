# -*- coding: utf-8 -*-
"""
Author: Evan Boretz
File: dNSDI_Final_Proj
Purpose: Calculate the difference in snow coverage between April 2025 and April 2026 within the Three Sisters Wilderness, OR using the Normalized Difference Snow Index (NDSI) and ArcPy.
Date: 6/4/2026
"""
#import modules
import os
import arcpy

#spatial analyst import for ExtractByMask
from arcpy.sa import *
arcpy.CheckOutExtension("Spatial")

#define the workspace & allow to overwrite outputs
#must update the file path for user who opens and runs this code
arcpy.env.workspace = r"C:\Users\Evan\Documents\School\GEOG 462\Final Project\dNSDI\dNSDI_FinalProj.gdb"

arcpy.env.overwriteOutput = True
print("Workspace set and overwrite enabled.")

print(arcpy.ListRasters())

#create a list of feature classes and list of rasters. Print them to check!
shp = "ThreeSistersWild"
print(f"Shapefile found: {shp}")

#dictionary for rasters with years as values
mosaics = {
    "2025": "c2025_mosaic_ProjectRaster",
    "2026": "c2026_mosaic_ProjectRaster"
}

for year, mosaic_path in mosaics.items():
    print("Testing:", mosaic_path)
    arcpy.Describe(mosaic_path)

print(f"Rasters found: {mosaics['2025']}, {mosaics['2026']} \nAll rasters and shapefiles successfully accessed.")

#dictionary for bands with colors as key
bands_to_extract = {
    "Green": 2,         #band 3 is green for both mosaics --> ArcPro changes 'B3' to 'Band_2' when mosaicked
    "SWIR": 8           #band 8 is SWIR for both mosaics --> ArcPro changes 'B11' to 'Band_8' when mosaicked
}
print("Bands extracted: Green (Band 2), SWIR (Band 8)")

#new dictionary to hold clipped rasters
clip_rasters = {}

#run through my rasters in the dictionary, clip them to the wilderness shapefile, save them to geodatabase, then populate a  "clipped raster" dictionary
for year, mosaic_path in mosaics.items():
    out_name = f"y{year}_clip"
    result = ExtractByMask(mosaic_path, shp, "INSIDE")
    result.save(out_name)
    clip_rasters[out_name] = result

    print(f"Clipped {year} → {out_name}")

#extract green and swir bands for both mosaics and save into individual layers.
for year, mosaic_path in mosaics.items():
    raster = arcpy.Raster(f"y{year}_clip")
    for band_name, band_index in bands_to_extract.items():
        extracted = arcpy.ia.ExtractBand(raster, [band_index])
        out_name = f"{band_name}_{year}_clip"
        extracted.save(out_name)
        clip_rasters[out_name] = arcpy.Raster(out_name)
    
        print(f"  Extracted {band_name} (Band {band_index}) for {year} → {out_name}")

#Establish layer variables based on fcs and rasters list names
grn_25 = clip_rasters["Green_2025_clip"]
swir_25 = clip_rasters["SWIR_2025_clip"]
grn_26 = clip_rasters["Green_2026_clip"]
swir_26 = clip_rasters["SWIR_2026_clip"]
print("Raster layers established for NSDI calculation.")

#mathmatical formulas for NSDI
nsdi_25 = (grn_25 - swir_25) / (grn_25 + swir_25)
nsdi_26 = (grn_26 - swir_26) / (grn_26 + swir_26)

print("NSDI calculated for both years.")

#save these NSDI rasters so they can be referenced
nsdi_25.save("NDSI_25")
nsdi_26.save("NDSI_26")
print("NSDI rasters saved to GDB.")

#Math formula for dNSDI (2025 - 2026) = difference and save
dnsdi = nsdi_26 - nsdi_25
dnsdi.save("dNSDI")
dnsdi = arcpy.Raster("dNSDI")
print("dNSDI calculated and saved to GDB.")

#Reclassify dNSDI into three groups. negative values -- snow loss, ~0 --> no change, >~0 --> snow gain
reclass_dnsdi = Con(
    dnsdi < -0.05,  1,   # snow LOSS
    Con(
        dnsdi <= 0.05, 2,   # no change
        3                    # snow GAIN
    )
)

reclass_dnsdi.save("dNSDI_reclass")
print("dNDSI reclassified and saved.")

#create an arbritrary field to put my calcualted area
shp_field = "ObjectID"

#what do we want the table to be called?
out_table = "dNSDI_area_table"

#now calculate area with tabulate area (best for raster use)
reclass_dnsdi.save("reclass_dNDSI")
arcpy.sa.TabulateArea(
    shp,
    shp_field,
    reclass_dnsdi,
    "Value",
    out_table
    )
print("Done — area table saved to GDB.")

#Update Cursor on table to convert area from square meters to hectares (divide by 10,000)
# add fields
arcpy.AddField_management(out_table, "Loss_ha", "DOUBLE")
arcpy.AddField_management(out_table, "NoChange_ha", "DOUBLE")
arcpy.AddField_management(out_table, "Gain_ha", "DOUBLE")

fields = ["VALUE_1", "VALUE_2", "VALUE_3", "Loss_ha", "NoChange_ha", "Gain_ha"]
# update cursor to calculate
with arcpy.da.UpdateCursor(out_table, fields) as cursor:
    for row in cursor:
        row[3] = row[0] / 10000
        row[4] = row[1] / 10000
        row[5] = row[2] / 10000
        cursor.updateRow(row)

print("Area fields calculated.")

#update an existing layout to palce my newly created layer into the map and update the name
aprx = arcpy.mp.ArcGISProject(r"C:\Users\Evan\Documents\School\GEOG 462\Final Project\dNSDI\dNSDI_FinalProj.aprx")
layout = aprx.listLayouts("DNSI")[0]
mf = layout.listElements("MAPFRAME_ELEMENT", "Map Frame")[0]

#grab map associated with frame and add dNDSI layer to it
lyr_map = mf.map
lyr_map.addDataFromPath(os.path.join(arcpy.env.workspace, "reclass_dNDSI"))
target_layer = lyr_map.listLayers("reclass_dNDSI")[0]

#identify the layer we want to present and rename it
target_layer = lyr_map.listLayers("reclass_dNDSI")[0]
target_layer.name = "Change in snow coverage" 

#update title 
title_elem = layout.listElements("TEXT_ELEMENT", "Text")[0]
title_elem.text = "Change in snow area coverage between April 2025 to April 2026 within the Three Sisters Wilderness, OR"

#update symbology to make labels to describe classification rather than simple values
sym = target_layer.symbology
groups = sym.colorizer.groups

for group in groups:
    for item in group.items:
        if item.values == ['1']:
            item.label = "Loss"
        elif item.values == ['2']:
            item.label = "No Change"
        elif item.values == ['3']:
            item.label = "Gain"

target_layer.symbology = sym

print("Layout updated successfully.")

#save the project
aprx.save()

#all complete
print("All processes completed successfully.")
