import os

import arcpy

# 1. Reference your currently open ArcGIS Pro project and Layout
aprx = arcpy.mp.ArcGISProject("CURRENT")
lyt = aprx.listLayouts()[0]
mf = lyt.listElements("MAPFRAME_ELEMENT")[0]
m = mf.map

# 2. Find the active HSI raster layer automatically
layers_found = m.listLayers("Geometric Mean HSI")
if not layers_found:
    raise RuntimeError(
        'Could not find a layer named "Geometric Mean HSI" in the Contents pane!'
    )

hsi_layer = layers_found[0]
print(f"Locked onto raster layer: '{hsi_layer.name}' -> {hsi_layer.dataSource}")

# 3. Find the bottom-right title Text Element automatically
title_elm = None
for elm in lyt.listElements("TEXT_ELEMENT"):
    if any(k in elm.text for k in ["30-Year", "HSI", "Tuna", "Kawakawa", "Longtail"]):
        title_elm = elm
        break

if title_elm is None:
    raise RuntimeError("Could not find the Title Text Element on the layout!")

# 4. Input & Output Directories (saves directly into your MS_Thesis project folder)
main_out_dir = (
    r"C:\Users\ashik\Downloads\Thesis - Geofiles\main\05_Outputs_1996Jun_2026May"
)
export_dir = (
    aprx.homeFolder
)  # C:\Users\ashik\OneDrive\Documents\ArcGIS\Projects\MS_Thesis
print(f"Exporting 300 DPI & 600 DPI PNGs directly to: {export_dir}\n")

# 5. Remaining 6 Species Strata (#9 to #32 = 24 Maps -> 48 PNG files)
species_batches = [
    (
        "03",
        "03_Frigate_Tuna_Neritic",
        "Frigate",
        "Frigate Tuna",
        "Auxis thazard",
    ),
    (
        "04",
        "04_Bullet_Tuna_Neritic",
        "Bullet",
        "Bullet Tuna",
        "Auxis rochei",
    ),
    (
        "05",
        "05_Yellowfin_Tuna_Epipelagic",
        "Yellowfin",
        "Yellowfin Tuna",
        "Thunnus albacares",
    ),
    (
        "06",
        "06_Skipjack_Tuna_Epipelagic",
        "Skipjack",
        "Skipjack Tuna",
        "Katsuwonus pelamis",
    ),
    (
        "07a",
        "07a_Bigeye_Tuna_Surface_Skin",
        "Bigeye_Surface",
        "Bigeye Tuna (Surface Layer)",
        "Thunnus obesus",
    ),
    (
        "07b",
        "07b_Bigeye_Tuna_Subsurface_155_200m",
        "Bigeye_Subsurface",
        "Bigeye Tuna (155-200 m Layer)",
        "Thunnus obesus",
    ),
]

seasons_info = [
    ("1_Monsoon_JJA", "Monsoon", "(June - August)"),
    ("2_PostMonsoon_SON", "Post-Monsoon", "(September - November)"),
    ("3_Winter_DJF", "Winter", "(December - February)"),
    ("4_PreMonsoon_MAM", "Pre-Monsoon", "(March - May)"),
]

# 6. Loop through all 24 maps (#9 to #32), swap data source, update text, and export 300 & 600 DPI PNGs
count = 9
for prefix_num, folder_name, sp_code, common_name, sci_name in species_batches:
    clim_folder = os.path.join(
        main_out_dir, folder_name, "01_Climatology_30Yr_1996Jun_2026May"
    )

    for s_code, s_title, s_months in seasons_info:
        tif_filename = f"{sp_code}_Geom_30Yr_SeasonClim_{s_code}.tif"

        # Swap the raster layer's workspace & dataset via connectionProperties
        old_conn = hsi_layer.connectionProperties
        new_conn = dict(old_conn)
        new_conn["connection_info"] = {"database": clim_folder}
        new_conn["dataset"] = tif_filename
        hsi_layer.updateConnectionProperties(
            old_conn, new_conn, auto_update_joins_and_relates=False
        )

        # Keep layer name locked as "Geometric Mean HSI" so the Legend never changes
        hsi_layer.name = "Geometric Mean HSI"

        # Update the 4-line text box (preserving bold line 1 and italic line 4)
        title_elm.text = (
            f"<BOL>30-Year (1996-2026) {s_title} HSI</BOL>\n"
            f"{s_months}\n"
            f"{common_name}\n"
            f"<ITA>{sci_name}</ITA>"
        )

        # Export both 300 DPI and 600 DPI PNGs matching your exact naming pattern
        for dpi in (300, 600):
            out_png_name = f"{prefix_num}_{sp_code}_Geom_30Yr_{s_code}_{dpi}.png"
            out_png_path = os.path.join(export_dir, out_png_name)
            lyt.exportToPNG(out_png_path, resolution=dpi)

        print(
            f"[Map #{count}/32 DONE] Exported 300 & 600 DPI PNGs: {prefix_num}_{sp_code}_Geom_30Yr_{s_code}_300/600.png"
        )
        count += 1

print(f"\nALL 48 PNG FILES (MAPS #9-#32 AT 300 & 600 DPI) SAVED TO:\n{export_dir}")
