# ============================================================================================
# STEP 2: BATCH EXPORT 2x2 ANNEX MAP PLATES USING ARCPY (ARCGIS PRO 3.x)
# Calibrated to exact raster ranges from Annex_Raster_Stats_Summary.csv!
#
# Layout_2x2 panel-to-map linkage (matching your project):
#   (a) Top-Left     -> "Basemap"  -> 1_Monsoon_JJA     (Jun-Aug)
#   (b) Top-Right    -> "Basemap1" -> 2_PostMonsoon_SON (Sep-Nov)
#   (c) Bottom-Left  -> "Basemap2" -> 3_Winter_DJF      (Dec-Feb)
#   (d) Bottom-Right -> "Basemap3" -> 4_PreMonsoon_MAM  (Mar-May)
# ============================================================================================
from pathlib import Path
import arcpy

# ============================================================================================
# 0. USER CONFIGURATION
# ============================================================================================
# Keep "CURRENT" when running inside ArcGIS Pro's Python Window with MS_Thesis.aprx open.
APRX_SOURCE = "CURRENT"
LAYOUT_NAME = "Layout_2x2"

SEASON_MAP_LINKS = [
    ("1_Monsoon_JJA", "Basemap"),
    ("2_PostMonsoon_SON", "Basemap1"),
    ("3_Winter_DJF", "Basemap2"),
    ("4_PreMonsoon_MAM", "Basemap3"),
]

ANNEX_ROOT = Path(r"C:\Users\ashik\Downloads\Thesis - Geofiles\main\05_Outputs_1996Jun_2026May\06_Annex_Maps")
DIR_ANNEX_A = ANNEX_ROOT / "01_AnnexA_DeltaHSI_P6_minus_P1"
DIR_ANNEX_B_CLIM = ANNEX_ROOT / "02_AnnexB_Seasonal_Drivers_30YrClim"
DIR_ANNEX_B_ANOM = ANNEX_ROOT / "03_AnnexB_Driver_Anomalies_P6_minus_P1"

OUT_PLATES_A = ANNEX_ROOT / "04_Exported_2x2_Plates" / "AnnexA_DeltaHSI_P6_minus_P1"
OUT_PLATES_B = ANNEX_ROOT / "04_Exported_2x2_Plates" / "AnnexB_Seasonal_Drivers_30YrClim"
OUT_PLATES_B_ANOM = ANNEX_ROOT / "04_Exported_2x2_Plates" / "AnnexB_Driver_Anomalies_P6_minus_P1"

for d in [OUT_PLATES_A, OUT_PLATES_B, OUT_PLATES_B_ANOM]:
    d.mkdir(parents=True, exist_ok=True)

# Export toggles
RUN_ANNEX_A = True              # 8 plates: Seasonal Delta-HSI (P6 - P1)
RUN_ANNEX_B_CLIM = True         # 7 plates: 30-Yr Seasonal Driver Climatologies
RUN_ANNEX_B_ANOM = False        # Optional: set True to also export 4 significant-driver anomaly plates
EXPORT_DPI = 300                # Use 300 for fast draft, 600 for final print
EXPORT_PDF = True               # Vector PDF for LaTeX
EXPORT_PNG = True               # Lossless PNG for Word / quick inspection

# Optional: custom Red-White-Blue diverging .lyrx path for Delta-HSI (leave None for system ramp)
CUSTOM_DELTA_HSI_LYRX = None

# ============================================================================================
# 1. JOB DEFINITIONS (CALIBRATED TO ACTUAL ANNEX RASTER STATS)
# ============================================================================================
# Annex A actual global span across all 8 strata: -0.3594 to +0.3101 (P02/P98: -0.247 to +0.237)
# Shared symmetric [-0.35, +0.35] keeps 0.00 centered on all 8 plates with clean labels.
ANNEX_A_JOBS = [
    ("01_Kawakawa", "Kawakawa", "Kawakawa (Neritic Shelf)", "Euthynnus affinis"),
    ("02_Longtail", "Longtail", "Longtail Tuna (Neritic Shelf)", "Thunnus tonggol"),
    ("03_Frigate", "Frigate", "Frigate Tuna (Neritic Shelf)", "Auxis thazard"),
    ("04_Bullet", "Bullet", "Bullet Tuna (Neritic Shelf)", "Auxis rochei"),
    ("05_Yellowfin", "Yellowfin", "Yellowfin Tuna (Epipelagic Oceanic)", "Thunnus albacares"),
    ("06_Skipjack", "Skipjack", "Skipjack Tuna (Epipelagic Oceanic)", "Katsuwonus pelamis"),
    ("07a_Bigeye_Surface", "Bigeye_Surface", "Bigeye Tuna (Surface Skin Layer)", "Thunnus obesus"),
    ("07b_Bigeye_Subsurface", "Bigeye_Subsurface", "Bigeye Tuna (155–200 m Layer)", "Thunnus obesus"),
]

# Calibrated Annex B 30-Yr Seasonal Climatology bounds:
# (out_prefix, drv_code, title_line2, title_line3, legend_name, vmin, vmax, min_lbl, max_lbl, ramp_candidates, invert_ramp)
ANNEX_B_CLIM_JOBS = [
    (
        "01_SST_Surface",
        "01_SST_Surface_C",
        "Sea Surface Temperature (0.5 m)",
        "CMEMS Physics (1996–2026)",
        "SST (°C)",
        22.0, 30.0, "22.0", "30.0",        # Actual: 22.17 - 29.52 C
        ["Red-Yellow-Blue (Continuous)", "Spectral (Continuous)", "Temperature"],
        True,   # Blue (cool) -> Red (warm)
    ),
    (
        "02_SSS_Surface",
        "02_SSS_Surface_PSU",
        "Sea Surface Salinity (0.5 m)",
        "CMEMS Physics (1996–2026)",
        "SSS (PSU)",
        15.0, 33.0, "≤15.0", "33.0",       # Actual: 2.98 (estuary mouth) - 32.49 PSU; keeps shelf/offshore contrast sharp
        ["Yellow-Green-Blue (Continuous)", "Green-Blue (Continuous)", "Blues (Continuous)"],
        False,
    ),
    (
        "03_Chla_Surface",
        "03_Chla_Surface_mgm3",
        "Surface Chlorophyll-a (0.5 m)",
        "CMEMS GlobColour 4 km (1997–2026)",
        "Chl-a (mg m⁻³)",
        0.15, 3.50, "0.15", "≥3.50",       # Actual: 0.16 - 5.14 (P98 = 3.64) mg m-3
        ["Yellow-Green (Continuous)", "Green-Blue (Continuous)", "Greens (Continuous)"],
        False,
    ),
    (
        "04_SSH_Surface",
        "04_SSH_Surface_m",
        "Sea Surface Height (0.5 m)",
        "CMEMS Physics (1996–2026)",
        "SSH (m)",
        0.45, 0.95, "0.45", "0.95",        # Actual: 0.47 - 0.95 m
        ["Red-Yellow-Blue (Continuous)", "Spectral (Continuous)", "Blue-Purple (Continuous)"],
        True,
    ),
    (
        "05_Temp_Subsurface",
        "05_Temp_Subsurface_C",
        "Subsurface Temperature (155–200 m)",
        "CMEMS Physics (1996–2026)",
        "Temp (°C)",
        14.5, 16.8, "14.5", "16.8",        # Actual: 14.54 - 16.64 C
        ["Red-Yellow-Blue (Continuous)", "Spectral (Continuous)", "Temperature"],
        True,
    ),
    (
        "06_Sal_Subsurface",
        "06_Sal_Subsurface_PSU",
        "Subsurface Salinity (155–200 m)",
        "CMEMS Physics (1996–2026)",
        "Salinity (PSU)",
        34.88, 34.96, "34.88", "34.96",    # Actual: 34.889 - 34.957 PSU
        ["Yellow-Green-Blue (Continuous)", "Green-Blue (Continuous)", "Blues (Continuous)"],
        False,
    ),
    (
        "07_Chla_Subsurface",
        "07_Chla_Subsurface_mgm3",
        "Subsurface Chlorophyll-a (155–200 m)",
        "CMEMS BGC PISCES (1996–2026)",
        "Chl-a (mg m⁻³)",
        0.065, 0.115, "0.065", "0.115",    # Actual: 0.067 - 0.113 mg m-3
        ["Yellow-Green (Continuous)", "Green-Blue (Continuous)", "Greens (Continuous)"],
        False,
    ),
]

# Calibrated Optional P6 - P1 spatial anomaly plates for the 4 significant-trend drivers
ANNEX_B_ANOM_JOBS = [
    ("01_Delta_SST_Surface", "01_SST_Surface_C", "Sea Surface Temperature Shift (0.5 m)", "P6 (2021–2026) minus P1 (1996–2001)", "ΔSST (°C)", -2.00, 2.00, "−2.0", "+2.0", ["Red-Yellow-Blue (Continuous)", "Spectral (Continuous)"], True),
    ("02_Delta_SSS_Surface", "02_SSS_Surface_PSU", "Sea Surface Salinity Shift (0.5 m)", "P6 (2021–2026) minus P1 (1996–2001)", "ΔSSS (PSU)", -5.00, 5.00, "≤−5.0", "≥+5.0", ["Red-Yellow-Blue (Continuous)", "Spectral (Continuous)"], False),
    ("04_Delta_SSH_Surface", "04_SSH_Surface_m", "Sea Surface Height Shift (0.5 m)", "P6 (2021–2026) minus P1 (1996–2001)", "ΔSSH (m)", 0.05, 0.18, "+0.05", "+0.18", ["Yellow-Orange-Red (Continuous)", "Oranges (Continuous)", "Reds (Continuous)"], False),
    ("05_Delta_Temp_Subsurface", "05_Temp_Subsurface_C", "Subsurface Temperature Shift (155–200 m)", "P6 (2021–2026) minus P1 (1996–2001)", "ΔTemp (°C)", 0.15, 1.65, "+0.15", "+1.65", ["Yellow-Orange-Red (Continuous)", "Oranges (Continuous)", "Reds (Continuous)"], False),
]


# ============================================================================================
# 2. ARCPY HELPER FUNCTIONS
# ============================================================================================
def get_raster_layer(m):
    """Returns the single thematic raster layer in a basemap (immune to layer renames)."""
    rasters = [lyr for lyr in m.listLayers() if lyr.isRasterLayer]
    if not rasters:
        raise RuntimeError(f"No raster layer found in map '{m.name}'.")
    return rasters[0]


def find_title_element(lyt):
    """Finds 'Title_Text' if renamed, otherwise detects the bottom-right title block."""
    elems = lyt.listElements("TEXT_ELEMENT")
    for e in elems:
        if e.name.strip().lower() == "title_text":
            return e
    for e in elems:
        txt = (e.text or "").lower()
        if "overall hsi" in txt or "bigeye" in txt or "1996" in txt:
            return e
    raise RuntimeError(
        "Could not locate the title text box in Layout_2x2. "
        "Please rename your bottom-right title text element to 'Title_Text' in Contents."
    )


def get_color_ramp(aprx, candidate_names):
    """Finds the first available ArcGIS Pro system color ramp matching candidate_names."""
    for name in candidate_names:
        matches = aprx.listColorRamps(name)
        if matches:
            return matches[0]
    for name in candidate_names:
        key = name.split("(")[0].strip()
        matches = aprx.listColorRamps(f"*{key}*")
        if matches:
            return matches[0]
    raise RuntimeError(f"None of the color ramps {candidate_names} were found in your ArcGIS Pro styles.")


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
    """Replaces GeoTIFF source and locks identical stretch bounds & color ramp via CIM V3."""
    tif_path = Path(tif_path)
    if not tif_path.exists():
        raise FileNotFoundError(f"GeoTIFF not found: {tif_path}")

    old_conn = lyr.connectionProperties
    new_conn = {
        "connection_info": {"database": str(tif_path.parent)},
        "dataset": tif_path.name,
        "workspace_factory": "Raster",
    }
    lyr.updateConnectionProperties(old_conn, new_conn, validate=False)

    if lyrx_template and Path(lyrx_template).exists():
        arcpy.management.ApplySymbologyFromLayer(lyr, str(lyrx_template), update_symbology="MAINTAIN")
    else:
        sym = lyr.symbology
        if hasattr(sym, "updateColorizer"):
            sym.updateColorizer("RasterStretchColorizer")
        sym.colorizer.stretchType = "MinimumMaximum"
        sym.colorizer.colorRamp = get_color_ramp(aprx, ramp_candidates)
        lyr.symbology = sym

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
    if hasattr(col, "minLabel"):
        col.minLabel = str(min_lbl)
    if hasattr(col, "maxLabel"):
        col.maxLabel = str(max_lbl)

    lyr.setDefinition(cim_lyr)
    lyr.name = legend_name


def export_layout(lyt, out_dir, file_stem):
    if EXPORT_PNG:
        out_png = out_dir / f"{file_stem}_{EXPORT_DPI}dpi.png"
        lyt.exportToPNG(str(out_png), resolution=EXPORT_DPI)
    if EXPORT_PDF:
        out_pdf = out_dir / f"{file_stem}.pdf"
        lyt.exportToPDF(str(out_pdf), resolution=EXPORT_DPI, image_compression="DEFLATE")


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

print(f"Connected to layout '{lyt.name}' | Title element: '{title_elm.name}'")

if RUN_ANNEX_A:
    print("\n--- EXPORTING ANNEX A: 8 SEASONAL DELTA-HSI (P6 - P1) 2x2 PLATES ---")
    delta_vmin, delta_vmax = -0.35, 0.35
    delta_ramps = ["Red-Yellow-Blue (Continuous)", "Spectral (Continuous)"]

    for out_prefix, sp_code, display_name, sci_name in ANNEX_A_JOBS:
        for s_label, _ in SEASON_MAP_LINKS:
            m = map_objs[s_label]
            r_lyr = get_raster_layer(m)
            tif = DIR_ANNEX_A / f"{sp_code}_DeltaHSI_P6_minus_P1_{s_label}.tif"
            swap_raster_and_style(
                aprx=aprx,
                lyr=r_lyr,
                tif_path=tif,
                legend_name="ΔHSI (P6 − P1)",
                vmin=delta_vmin,
                vmax=delta_vmax,
                min_lbl="−0.35",
                max_lbl="+0.35",
                ramp_candidates=delta_ramps,
                invert_ramp=False,
                lyrx_template=CUSTOM_DELTA_HSI_LYRX,
            )

        title_elm.text = (
            f"<BOL>Seasonal Habitat Shift (ΔHSI: P6 − P1)</BOL>\n"
            f"{display_name}\n"
            f"<ITA>{sci_name}</ITA>"
        )
        export_layout(lyt, OUT_PLATES_A, f"AnnexA_{out_prefix}_DeltaHSI_2x2")
        print(f"  [EXPORTED] AnnexA_{out_prefix}_DeltaHSI_2x2")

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
        for s_label, _ in SEASON_MAP_LINKS:
            m = map_objs[s_label]
            r_lyr = get_raster_layer(m)
            tif = DIR_ANNEX_B_CLIM / f"{drv_code}_30YrClim_{s_label}.tif"
            swap_raster_and_style(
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
        print(f"  [EXPORTED] AnnexB_{out_prefix}_30YrClim_2x2")

if RUN_ANNEX_B_ANOM:
    print("\n--- EXPORTING OPTIONAL ANNEX B: 4 SIGNIFICANT DRIVER ANOMALY PLATES ---")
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
        for s_label, _ in SEASON_MAP_LINKS:
            m = map_objs[s_label]
            r_lyr = get_raster_layer(m)
            tif = DIR_ANNEX_B_ANOM / f"{drv_code}_Delta_P6_minus_P1_{s_label}.tif"
            swap_raster_and_style(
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
            f"<BOL>Semi-Decadal Driver Shift (P6 − P1)</BOL>\n"
            f"{t_line2}\n"
            f"<ITA>{t_line3}</ITA>"
        )
        export_layout(lyt, OUT_PLATES_B_ANOM, f"AnnexB_{out_prefix}_2x2")
        print(f"  [EXPORTED] AnnexB_{out_prefix}_2x2")

print("\nALL REQUESTED 2x2 ANNEX PLATES EXPORTED SUCCESSFULLY.")
