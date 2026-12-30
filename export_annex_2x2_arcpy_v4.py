# ============================================================================================
# STEP 2 (v4): BATCH EXPORT 2x2 ANNEX MAP PLATES USING ARCPY (ARCGIS PRO 3.x)
# Updates in v4:
#   1. Exports BOTH 300 dpi and 600 dpi files (PNG and PDF) for every plate.
#   2. Improved SST colorbar contrast: tightened to [<=23.0, 29.6] deg C on inverted Spectral
#      ramp so JJA (29.2 C), SON (28.9 C), and MAM (28.6 C) separate visually while preserving
#      the full winter (DJF) coastal cooling gradient on one honest shared scale.
#   3. Safe legend label ordering: applies minLabel/maxLabel via arcpy.mp AFTER CIM stretch
#      locking so High/Low legend labels can never flip or revert to "0.1 / 1.0".
#   4. 100% pure-ASCII source (\uXXXX escapes + "mg/m\u00b3") for clean Windows/Times New Roman
#      rendering, with all 3 Annex sets enabled (8 Annex A + 7 Annex B Clim + 4 Annex B Anom).
# ============================================================================================
from pathlib import Path
import arcpy

# ============================================================================================
# 0. USER CONFIGURATION
# ============================================================================================
APRX_SOURCE = "CURRENT"
LAYOUT_NAME = "Layout_2x2"

SEASON_MAP_LINKS = [
    ("1_Monsoon_JJA", "Basemap"),
    ("2_PostMonsoon_SON", "Basemap1"),
    ("3_Winter_DJF", "Basemap2"),
    ("4_PreMonsoon_MAM", "Basemap3"),
]

ANNEX_ROOT = Path(
    r"C:\Users\ashik\Downloads\Thesis - Geofiles\main\05_Outputs_1996Jun_2026May\06_Annex_Maps"
)
DIR_ANNEX_A = ANNEX_ROOT / "01_AnnexA_DeltaHSI_P6_minus_P1"
DIR_ANNEX_B_CLIM = ANNEX_ROOT / "02_AnnexB_Seasonal_Drivers_30YrClim"
DIR_ANNEX_B_ANOM = ANNEX_ROOT / "03_AnnexB_Driver_Anomalies_P6_minus_P1"

OUT_PLATES_A = ANNEX_ROOT / "04_Exported_2x2_Plates" / "AnnexA_DeltaHSI_P6_minus_P1"
OUT_PLATES_B = ANNEX_ROOT / "04_Exported_2x2_Plates" / "AnnexB_Seasonal_Drivers_30YrClim"
OUT_PLATES_B_ANOM = (
    ANNEX_ROOT / "04_Exported_2x2_Plates" / "AnnexB_Driver_Anomalies_P6_minus_P1"
)

for d in [OUT_PLATES_A, OUT_PLATES_B, OUT_PLATES_B_ANOM]:
    d.mkdir(parents=True, exist_ok=True)

# Export toggles
RUN_ANNEX_A = True              # 8 plates: Seasonal Delta-HSI (P6 - P1)
RUN_ANNEX_B_CLIM = True         # 7 plates: 30-Yr Seasonal Driver Climatologies
RUN_ANNEX_B_ANOM = True         # 4 plates: P6 - P1 Anomalies for significant drivers
EXPORT_DPIS = [300, 600]        # Exports both 300 dpi (draft/Word) and 600 dpi (print/final)
EXPORT_PDF = True
EXPORT_PNG = True

CUSTOM_DELTA_HSI_LYRX = None

# Pure-ASCII Unicode escapes (immune to Windows cp1252 encoding issues)
DELTA = "\u0394"    # Greek capital Delta
ENDASH = "\u2013"   # En-dash
MINUS = "\u2212"    # True minus sign
DEG = "\u00b0"      # Degree symbol
SUP3 = "\u00b3"     # Superscript 3 (native in Times New Roman)
LEQ = "\u2264"      # Less than or equal
GEQ = "\u2265"      # Greater than or equal

# ============================================================================================
# 1. JOB DEFINITIONS (CALIBRATED TO ACTUAL ANNEX RASTER STATS)
# ============================================================================================
ANNEX_A_JOBS = [
    ("01_Kawakawa", "Kawakawa", "Kawakawa (Neritic Shelf)", "Euthynnus affinis"),
    ("02_Longtail", "Longtail", "Longtail Tuna (Neritic Shelf)", "Thunnus tonggol"),
    ("03_Frigate", "Frigate", "Frigate Tuna (Neritic Shelf)", "Auxis thazard"),
    ("04_Bullet", "Bullet", "Bullet Tuna (Neritic Shelf)", "Auxis rochei"),
    ("05_Yellowfin", "Yellowfin", "Yellowfin Tuna (Epipelagic Oceanic)", "Thunnus albacares"),
    ("06_Skipjack", "Skipjack", "Skipjack Tuna (Epipelagic Oceanic)", "Katsuwonus pelamis"),
    ("07a_Bigeye_Surface", "Bigeye_Surface", "Bigeye Tuna (Surface Skin Layer)", "Thunnus obesus"),
    (
        "07b_Bigeye_Subsurface",
        "Bigeye_Subsurface",
        f"Bigeye Tuna (155{ENDASH}200 m Layer)",
        "Thunnus obesus",
    ),
]

# Tuple fields:
# (out_prefix, drv_code, title_line2, title_line3, legend_name, vmin, vmax, min_lbl, max_lbl, ramp_candidates, invert_ramp)
ANNEX_B_CLIM_JOBS = [
    (
        "01_SST_Surface",
        "01_SST_Surface_C",
        "Sea Surface Temperature (0.5 m)",
        f"CMEMS Physics (1996{ENDASH}2026)",
        f"SST ({DEG}C)",
        23.0, 29.6, f"{LEQ}23.0", "29.6",   # Tightened from 22.0-30.0 + Spectral ramp for warm-season contrast
        ["Spectral (Continuous)", "Red-Yellow-Blue (Continuous)", "Temperature"],
        True,
    ),
    (
        "02_SSS_Surface",
        "02_SSS_Surface_PSU",
        "Sea Surface Salinity (0.5 m)",
        f"CMEMS Physics (1996{ENDASH}2026)",
        "SSS (PSU)",
        15.0, 33.0, f"{LEQ}15.0", "33.0",
        ["Yellow-Green-Blue (Continuous)", "Green-Blue (Continuous)", "Blues (Continuous)"],
        False,
    ),
    (
        "03_Chla_Surface",
        "03_Chla_Surface_mgm3",
        "Surface Chlorophyll-a (0.5 m)",
        f"CMEMS GlobColour 4 km (1997{ENDASH}2026)",
        f"Chl-a (mg/m{SUP3})",
        0.15, 3.50, "0.15", f"{GEQ}3.50",
        ["Yellow-Green (Continuous)", "Green-Blue (Continuous)", "Greens (Continuous)"],
        False,
    ),
    (
        "04_SSH_Surface",
        "04_SSH_Surface_m",
        "Sea Surface Height (0.5 m)",
        f"CMEMS Physics (1996{ENDASH}2026)",
        "SSH (m)",
        0.45, 0.95, "0.45", "0.95",
        ["Spectral (Continuous)", "Red-Yellow-Blue (Continuous)", "Blue-Purple (Continuous)"],
        True,
    ),
    (
        "05_Temp_Subsurface",
        "05_Temp_Subsurface_C",
        f"Subsurface Temperature (155{ENDASH}200 m)",
        f"CMEMS Physics (1996{ENDASH}2026)",
        f"Temp ({DEG}C)",
        14.5, 16.8, "14.5", "16.8",
        ["Spectral (Continuous)", "Red-Yellow-Blue (Continuous)", "Temperature"],
        True,
    ),
    (
        "06_Sal_Subsurface",
        "06_Sal_Subsurface_PSU",
        f"Subsurface Salinity (155{ENDASH}200 m)",
        f"CMEMS Physics (1996{ENDASH}2026)",
        "Salinity (PSU)",
        34.88, 34.96, "34.88", "34.96",
        ["Yellow-Green-Blue (Continuous)", "Green-Blue (Continuous)", "Blues (Continuous)"],
        False,
    ),
    (
        "07_Chla_Subsurface",
        "07_Chla_Subsurface_mgm3",
        f"Subsurface Chlorophyll-a (155{ENDASH}200 m)",
        f"CMEMS BGC PISCES (1996{ENDASH}2026)",
        f"Chl-a (mg/m{SUP3})",
        0.065, 0.115, "0.065", "0.115",
        ["Yellow-Green (Continuous)", "Green-Blue (Continuous)", "Greens (Continuous)"],
        False,
    ),
]

ANNEX_B_ANOM_JOBS = [
    (
        "01_Delta_SST_Surface",
        "01_SST_Surface_C",
        "Sea Surface Temperature Shift (0.5 m)",
        f"P6 (2021{ENDASH}2026) minus P1 (1996{ENDASH}2001)",
        f"{DELTA}SST ({DEG}C)",
        -2.00, 2.00, f"{MINUS}2.0", "+2.0",
        ["Red-Yellow-Blue (Continuous)", "Spectral (Continuous)"],
        True,
    ),
    (
        "02_Delta_SSS_Surface",
        "02_SSS_Surface_PSU",
        "Sea Surface Salinity Shift (0.5 m)",
        f"P6 (2021{ENDASH}2026) minus P1 (1996{ENDASH}2001)",
        f"{DELTA}SSS (PSU)",
        -5.00, 5.00, f"{LEQ}{MINUS}5.0", f"{GEQ}+5.0",
        ["Red-Yellow-Blue (Continuous)", "Spectral (Continuous)"],
        False,
    ),
    (
        "04_Delta_SSH_Surface",
        "04_SSH_Surface_m",
        "Sea Surface Height Shift (0.5 m)",
        f"P6 (2021{ENDASH}2026) minus P1 (1996{ENDASH}2001)",
        f"{DELTA}SSH (m)",
        0.05, 0.18, "+0.05", "+0.18",
        ["Yellow-Orange-Red (Continuous)", "Oranges (Continuous)", "Reds (Continuous)"],
        False,
    ),
    (
        "05_Delta_Temp_Subsurface",
        "05_Temp_Subsurface_C",
        f"Subsurface Temperature Shift (155{ENDASH}200 m)",
        f"P6 (2021{ENDASH}2026) minus P1 (1996{ENDASH}2001)",
        f"{DELTA}Temp ({DEG}C)",
        0.15, 1.65, "+0.15", "+1.65",
        ["Yellow-Orange-Red (Continuous)", "Oranges (Continuous)", "Reds (Continuous)"],
        False,
    ),
]


# ============================================================================================
# 2. ARCPY HELPER FUNCTIONS
# ============================================================================================
def get_raster_layer(m):
    rasters = [lyr for lyr in m.listLayers() if lyr.isRasterLayer]
    if not rasters:
        raise RuntimeError(f"No raster layer found in map '{m.name}'.")
    return rasters[0]


def find_title_element(lyt):
    elems = lyt.listElements("TEXT_ELEMENT")
    for e in elems:
        if e.name.strip().lower() == "title_text":
            return e
    for e in elems:
        txt = (e.text or "").lower()
        if (
            "overall hsi" in txt
            or "bigeye" in txt
            or "1996" in txt
            or "climatology" in txt
            or "habitat shift" in txt
            or "driver shift" in txt
        ):
            return e
    raise RuntimeError(
        "Could not locate the title text box in Layout_2x2. "
        "Please rename your bottom-right title text element to 'Title_Text' in Contents."
    )


def get_color_ramp(aprx, candidate_names):
    for name in candidate_names:
        matches = aprx.listColorRamps(name)
        if matches:
            return matches[0]
    for name in candidate_names:
        key = name.split("(")[0].strip()
        matches = aprx.listColorRamps(f"*{key}*")
        if matches:
            return matches[0]
    raise RuntimeError(
        f"None of the color ramps {candidate_names} were found in your ArcGIS Pro styles."
    )


def swap_raster_and_style(
    aprx,
    lyr,
    tif_path,
    legend_name,
    vmin,
    vmax,
    min_lbl,
    max_lbl,
    ramp_candidates,
    invert_ramp=False,
    lyrx_template=None,
):
    """Replaces GeoTIFF, locks shared numeric stretch bounds, and updates legend min/max labels."""
    tif_path = Path(tif_path)
    if not tif_path.exists():
        raise FileNotFoundError(f"GeoTIFF not found: {tif_path}")

    # 1. Update data source in-place
    old_conn = lyr.connectionProperties
    new_conn = {
        "connection_info": {"database": str(tif_path.parent)},
        "dataset": tif_path.name,
        "workspace_factory": "Raster",
    }
    lyr.updateConnectionProperties(old_conn, new_conn, validate=False)

    # 2. Apply color ramp and stretch type via high-level API
    if lyrx_template and Path(lyrx_template).exists():
        arcpy.management.ApplySymbologyFromLayer(
            lyr, str(lyrx_template), update_symbology="MAINTAIN"
        )
    else:
        sym = lyr.symbology
        if hasattr(sym, "updateColorizer"):
            sym.updateColorizer("RasterStretchColorizer")
        sym.colorizer.stretchType = "MinimumMaximum"
        sym.colorizer.colorRamp = get_color_ramp(aprx, ramp_candidates)
        sym.colorizer.invertColorRamp = bool(invert_ramp)
        lyr.symbology = sym

    # 3. Lock exact custom numeric stretch min/max via CIM
    try:
        cim_lyr = lyr.getDefinition("V3")
    except Exception:
        cim_lyr = lyr.getDefinition("V2")

    col = cim_lyr.colorizer
    col.stretchType = "MinimumMaximum"
    col.statsType = "GlobalStats"
    if hasattr(col, "useCustomStretchMinMax"):
        col.useCustomStretchMinMax = True
    if hasattr(col, "customStretchMin"):
        col.customStretchMin = float(vmin)
    if hasattr(col, "customStretchMax"):
        col.customStretchMax = float(vmax)
    if hasattr(col, "stretchStats") and col.stretchStats is not None:
        col.stretchStats.min = float(vmin)
        col.stretchStats.max = float(vmax)
    if hasattr(col, "invert"):
        col.invert = bool(invert_ramp)

    lyr.setDefinition(cim_lyr)

    # 4. Set legend min/max labels LAST via arcpy.mp (safe against CIM High/Low ordering)
    sym_post = lyr.symbology
    sym_post.colorizer.minLabel = str(min_lbl)
    sym_post.colorizer.maxLabel = str(max_lbl)
    lyr.symbology = sym_post

    lyr.name = legend_name
    return lyr.symbology.colorizer.minLabel, lyr.symbology.colorizer.maxLabel


def export_layout(lyt, out_dir, file_stem):
    """Exports the layout at every DPI in EXPORT_DPIS (e.g., 300 and 600 dpi)."""
    for dpi in EXPORT_DPIS:
        if EXPORT_PNG:
            out_png = out_dir / f"{file_stem}_{dpi}dpi.png"
            lyt.exportToPNG(str(out_png), resolution=dpi)
        if EXPORT_PDF:
            out_pdf = out_dir / f"{file_stem}_{dpi}dpi.pdf"
            lyt.exportToPDF(str(out_pdf), resolution=dpi, image_compression="DEFLATE")


# ============================================================================================
# 3. MAIN EXECUTION
# ============================================================================================
aprx = arcpy.mp.ArcGISProject(APRX_SOURCE)
lyt = aprx.listLayouts(LAYOUT_NAME)[0]
title_elm = find_title_element(lyt)

map_objs = {}
for s_label, m_name in SEASON_MAP_LINKS:
    matches = aprx.listMaps(m_name)
    if not matches:
        raise RuntimeError(f"Map '{m_name}' not found in project.")
    map_objs[s_label] = matches[0]

dpi_str = ", ".join(f"{d} dpi" for d in EXPORT_DPIS)
print(f"Connected to layout '{lyt.name}' | Title element: '{title_elm.name}' | Exports: {dpi_str}")

if RUN_ANNEX_A:
    print("\n--- EXPORTING ANNEX A: 8 SEASONAL DELTA-HSI (P6 - P1) 2x2 PLATES ---")
    delta_vmin, delta_vmax = -0.30, 0.30
    delta_ramps = ["Red-Yellow-Blue (Continuous)", "Spectral (Continuous)"]

    for out_prefix, sp_code, display_name, sci_name in ANNEX_A_JOBS:
        lbl_check = None
        for s_label, _ in SEASON_MAP_LINKS:
            m = map_objs[s_label]
            r_lyr = get_raster_layer(m)
            tif = DIR_ANNEX_A / f"{sp_code}_DeltaHSI_P6_minus_P1_{s_label}.tif"
            lbl_check = swap_raster_and_style(
                aprx=aprx,
                lyr=r_lyr,
                tif_path=tif,
                legend_name=f"{DELTA}HSI (P6 {MINUS} P1)",
                vmin=delta_vmin,
                vmax=delta_vmax,
                min_lbl=f"{MINUS}0.30",
                max_lbl="+0.30",
                ramp_candidates=delta_ramps,
                invert_ramp=False,
                lyrx_template=CUSTOM_DELTA_HSI_LYRX,
            )

        title_elm.text = (
            f"<BOL>Seasonal Habitat Shift ({DELTA}HSI: P6 {MINUS} P1)</BOL>\n"
            f"{display_name}\n"
            f"<ITA>{sci_name}</ITA>"
        )
        export_layout(lyt, OUT_PLATES_A, f"AnnexA_{out_prefix}_DeltaHSI_2x2")
        print(f"  [EXPORTED] AnnexA_{out_prefix}_DeltaHSI_2x2 ({dpi_str}) | Legend: {lbl_check[0]} to {lbl_check[1]}")

if RUN_ANNEX_B_CLIM:
    print("\n--- EXPORTING ANNEX B: 7 SEASONAL 30-YR DRIVER 2x2 PLATES ---")
    for (
        out_prefix,
        drv_code,
        t_line2,
        t_line3,
        leg_name,
        vmin,
        vmax,
        min_lbl,
        max_lbl,
        ramps,
        inv,
    ) in ANNEX_B_CLIM_JOBS:
        lbl_check = None
        for s_label, _ in SEASON_MAP_LINKS:
            m = map_objs[s_label]
            r_lyr = get_raster_layer(m)
            tif = DIR_ANNEX_B_CLIM / f"{drv_code}_30YrClim_{s_label}.tif"
            lbl_check = swap_raster_and_style(
                aprx=aprx,
                lyr=r_lyr,
                tif_path=tif,
                legend_name=leg_name,
                vmin=vmin,
                vmax=vmax,
                min_lbl=min_lbl,
                max_lbl=max_lbl,
                ramp_candidates=ramps,
                invert_ramp=inv,
            )

        title_elm.text = (
            f"<BOL>30-Year Seasonal Climatology</BOL>\n"
            f"{t_line2}\n"
            f"<ITA>{t_line3}</ITA>"
        )
        export_layout(lyt, OUT_PLATES_B, f"AnnexB_{out_prefix}_30YrClim_2x2")
        print(f"  [EXPORTED] AnnexB_{out_prefix}_30YrClim_2x2 ({dpi_str}) | Legend: {lbl_check[0]} to {lbl_check[1]}")

if RUN_ANNEX_B_ANOM:
    print("\n--- EXPORTING ANNEX B ANOMALIES: 4 SIGNIFICANT DRIVER SHIFT PLATES ---")
    for (
        out_prefix,
        drv_code,
        t_line2,
        t_line3,
        leg_name,
        vmin,
        vmax,
        min_lbl,
        max_lbl,
        ramps,
        inv,
    ) in ANNEX_B_ANOM_JOBS:
        lbl_check = None
        for s_label, _ in SEASON_MAP_LINKS:
            m = map_objs[s_label]
            r_lyr = get_raster_layer(m)
            tif = DIR_ANNEX_B_ANOM / f"{drv_code}_Delta_P6_minus_P1_{s_label}.tif"
            lbl_check = swap_raster_and_style(
                aprx=aprx,
                lyr=r_lyr,
                tif_path=tif,
                legend_name=leg_name,
                vmin=vmin,
                vmax=vmax,
                min_lbl=min_lbl,
                max_lbl=max_lbl,
                ramp_candidates=ramps,
                invert_ramp=inv,
            )

        title_elm.text = (
            f"<BOL>Semi-Decadal Driver Shift (P6 {MINUS} P1)</BOL>\n"
            f"{t_line2}\n"
            f"<ITA>{t_line3}</ITA>"
        )
        export_layout(lyt, OUT_PLATES_B_ANOM, f"AnnexB_{out_prefix}_2x2")
        print(f"  [EXPORTED] AnnexB_{out_prefix}_2x2 ({dpi_str}) | Legend: {lbl_check[0]} to {lbl_check[1]}")

print(f"\nALL 19 ANNEX 2x2 PLATES EXPORTED AT {dpi_str}.")
