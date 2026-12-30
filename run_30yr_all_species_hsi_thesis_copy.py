# ============================================================================================
# MASTER 30-YEAR (JUNE 1996 - MAY 2026) MULTI-SPECIES TUNA HSI PIPELINE
# 30 Continuous Cycles | 4 Equal 3-Month Seasons (JJA, SON, DJF, MAM)
# Hierarchical Averaging: 3 Months -> Annual Season -> 5-Year Semi-Decadal Pentad
# Includes Bathymetry as 5th Parameter per Unanimous Supervisor Directive
# ============================================================================================
import os
import warnings
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
import rioxarray
import xarray as xr
from rasterio.enums import Resampling

os.environ["SHAPE_RESTORE_SHX"] = "YES"
warnings.filterwarnings("ignore")

# ============================================================================================
# 0. PIPELINE CONFIGURATION TOGGLES
# ============================================================================================
# Option B (True = Recommended): Standardized 5 Core Parameters
# (Temp, Sal, Chl-a, SSH/SSHA, Bathymetry) across all species.
USE_STRICT_5_CORE_PARAMS = True
EXPORT_ALL_360_MONTHLY_TIFS = True

# ============================================================================================
# 1. FILE PATHS (Pointing to main directory and June 1996 - May 2026 files)
# ============================================================================================
MAIN_DIR = Path(r"/path/to/main_directory")  # Update this path to local directory

EEZ_PATH = MAIN_DIR / "01_Boundary" / "Bangladesh_EEZ.shp"
BATHY_PATH = MAIN_DIR / "02_Bathymetry" / "Bathymetry_m.tif"

PHY_SURF_PATH = MAIN_DIR / "03_Copernicus_Phy" / "CMEMS_Phy_Surface_1996Jun_2026May.nc"
PHY_SUB_PATH = (
    MAIN_DIR / "03_Copernicus_Phy" / "CMEMS_Phy_Subsurface_155_200m_1996Jun_2026May.nc"
)

CHL_MOD_SURF_PATH = (
    MAIN_DIR / "04_GlobColour_Chl" / "CMEMS_Chl_ModelSurface_1996Jun_1997Aug.nc"
)
CHL_SAT_SURF_PATH = (
    MAIN_DIR / "04_GlobColour_Chl" / "CMEMS_Chl_Sat4km_1997Sep_2026May.nc"
)
CHL_SUB_PATH = (
    MAIN_DIR / "04_GlobColour_Chl" / "CMEMS_Chl_Subsurface_155_200m_1996Jun_2026May.nc"
)

OUT_ROOT = MAIN_DIR / "05_Outputs_1996Jun_2026May"
OUT_ROOT.mkdir(parents=True, exist_ok=True)

# ============================================================================================
# 2. LOAD EEZ BOUNDARY & BUILD MASTER 4 KM SPATIAL TEMPLATE
# ============================================================================================
print("=" * 95)
print(
    "STAGE 1: LOADING BOUNDARY & ALIGNING 360 MONTHS (1996-06 TO 2026-05) TO 4 KM MASTER GRID"
)
print("=" * 95)

eez_gdf = gpd.read_file(EEZ_PATH)
eez_gdf = (
    eez_gdf.set_crs("EPSG:4326") if eez_gdf.crs is None else eez_gdf.to_crs("EPSG:4326")
)

ds_chl_sat = xr.open_dataset(CHL_SAT_SURF_PATH)
chl_sat_da = (
    ds_chl_sat["CHL"]
    .rename({"longitude": "x", "latitude": "y"})
    .rio.write_crs("EPSG:4326")
)
chl_sat_clipped = chl_sat_da.rio.clip(eez_gdf.geometry, eez_gdf.crs, drop=True)

# 2D Master 4 km Template
master_template = chl_sat_clipped.isel(time=0, drop=True)
H, W = master_template.shape

# Align Static GEBCO Bathymetry (positive depth in meters)
print("Aligning GEBCO Bathymetry to 4 km master grid...")
bathy_raw = rioxarray.open_rasterio(BATHY_PATH, masked=True).squeeze(drop=True)
if bathy_raw.rio.crs is None:
    bathy_raw = bathy_raw.rio.write_crs("EPSG:4326")
bathy_grid = bathy_raw.rio.reproject_match(
    master_template, resampling=Resampling.bilinear
)
bathy_vals = np.where(
    (bathy_grid.values >= 0) & (bathy_grid.values <= 6000),
    bathy_grid.values,
    np.nan,
).astype(np.float32)

# ============================================================================================
# 3. PRE-ALIGN ALL 360 MONTHLY ENVIRONMENTAL GRIDS INTO RAM (1996-06 TO 2026-05)
# ============================================================================================
ds_phy_surf = xr.open_dataset(PHY_SURF_PATH)
ds_phy_sub = xr.open_dataset(PHY_SUB_PATH)
ds_chl_mod = xr.open_dataset(CHL_MOD_SURF_PATH)
ds_chl_sub = xr.open_dataset(CHL_SUB_PATH)

dates_pd = pd.to_datetime(ds_phy_surf["time"].values)
month_strs = dates_pd.strftime("%Y-%m").values
cal_years_arr = dates_pd.year.values
cal_months_arr = dates_pd.month.values
n_months = len(month_strs)

# Assign Cycle Year (June of Year Y to May of Year Y+1 = Cycle Year Y, 1996..2025)
cycle_years_arr = np.where(cal_months_arr >= 6, cal_years_arr, cal_years_arr - 1)

sst_surf_3d = np.full((n_months, H, W), np.nan, dtype=np.float32)
sss_surf_3d = np.full((n_months, H, W), np.nan, dtype=np.float32)
ssh_surf_3d = np.full((n_months, H, W), np.nan, dtype=np.float32)
mld_surf_3d = np.full((n_months, H, W), np.nan, dtype=np.float32)
vel_surf_3d = np.full((n_months, H, W), np.nan, dtype=np.float32)
chl_surf_3d = np.full((n_months, H, W), np.nan, dtype=np.float32)

temp_sub_3d = np.full((n_months, H, W), np.nan, dtype=np.float32)
sal_sub_3d = np.full((n_months, H, W), np.nan, dtype=np.float32)
chl_sub_3d = np.full((n_months, H, W), np.nan, dtype=np.float32)


def reproject_slice_to_4km(da_2d):
    """Takes a 2D xarray slice (lat/lon), assigns CRS, and bilinearly matches the 4 km template."""
    if "longitude" in da_2d.dims or "longitude" in da_2d.coords:
        da_2d = da_2d.rename({"longitude": "x", "latitude": "y"})
    da_2d = da_2d.rio.write_crs("EPSG:4326")
    matched = da_2d.rio.reproject_match(
        master_template, resampling=Resampling.bilinear
    ).values
    return np.where(np.abs(matched) < 1e10, matched, np.nan).astype(np.float32)


print(f"Aligning {n_months} monthly slices (1996-06 to 2026-05) to 4 km master grid...")
for idx, m_str in enumerate(month_strs):
    # 1. Surface Physics (isel depth=0)
    p_surf = ds_phy_surf.isel(time=idx)
    if "depth" in p_surf.dims:
        p_surf = p_surf.isel(depth=0, drop=True)

    sst_surf_3d[idx] = reproject_slice_to_4km(p_surf["thetao"])
    sss_surf_3d[idx] = reproject_slice_to_4km(p_surf["so"])
    ssh_surf_3d[idx] = reproject_slice_to_4km(p_surf["zos"])
    mld_surf_3d[idx] = reproject_slice_to_4km(p_surf["mlotst"])

    u_val = reproject_slice_to_4km(p_surf["uo"])
    v_val = reproject_slice_to_4km(p_surf["vo"])
    vel_surf_3d[idx] = np.sqrt(u_val**2 + v_val**2)

    # 2. Surface Chlorophyll-a (1996-06..1997-08 from Model; 1997-09..2026-05 from 4 km Satellite)
    if m_str < "1997-09":
        c_mod = ds_chl_mod.sel(
            time=ds_phy_surf["time"].isel(time=idx), method="nearest"
        )
        if "depth" in c_mod.dims:
            c_mod = c_mod.isel(depth=0, drop=True)
        chl_surf_3d[idx] = reproject_slice_to_4km(c_mod["chl"])
    else:
        c_sat = chl_sat_clipped.sel(
            time=ds_phy_surf["time"].isel(time=idx), method="nearest"
        )
        c_vals = c_sat.values
        chl_surf_3d[idx] = np.where(np.abs(c_vals) < 1e10, c_vals, np.nan).astype(
            np.float32
        )

    # 3. Subsurface (155-200 m) Physics & Chlorophyll for Bigeye Mesopelagic Stratum
    p_sub = ds_phy_sub.isel(time=idx).mean(dim="depth", skipna=True)
    temp_sub_3d[idx] = reproject_slice_to_4km(p_sub["thetao"])
    sal_sub_3d[idx] = reproject_slice_to_4km(p_sub["so"])

    c_sub = ds_chl_sub.isel(time=idx).mean(dim="depth", skipna=True)
    chl_sub_3d[idx] = reproject_slice_to_4km(c_sub["chl"])

    if (idx + 1) % 60 == 0 or idx == n_months - 1:
        print(f"    Aligned {idx + 1}/{n_months} months (through {m_str})")

# Compute Sea Surface Height Anomaly (SSHA) relative to the 30-year (1996-06 to 2026-05) pixel-wise mean
ssh_30yr_mean = np.nanmean(ssh_surf_3d, axis=0, keepdims=True)
ssha_surf_3d = ssh_surf_3d - ssh_30yr_mean


# ============================================================================================
# 4. TRAPEZOIDAL SUTABILITY & GEOTIFF EXPORT HELPERS
# ============================================================================================
def calc_trapezoid_si_3d(arr, v1, v2, v3, v4, base_min=0.1):
    """Vectorized 3D trapezoidal suitability Index (SI) calculator [0.1 - 1.0]."""
    min_tol, opt_low, opt_high, max_tol = sorted(
        [float(v1), float(v2), float(v3), float(v4)]
    )
    si = np.full(arr.shape, np.nan, dtype=np.float32)
    valid = ~np.isnan(arr)

    opt_mask = valid & (arr >= opt_low) & (arr <= opt_high)
    si[opt_mask] = 1.0

    if opt_low > min_tol:
        rise_mask = valid & (arr >= min_tol) & (arr < opt_low)
        si[rise_mask] = base_min + (1.0 - base_min) * (arr[rise_mask] - min_tol) / (
            opt_low - min_tol
        )

    if max_tol > opt_high:
        fall_mask = valid & (arr > opt_high) & (arr <= max_tol)
        si[fall_mask] = 1.0 - (1.0 - base_min) * (arr[fall_mask] - opt_high) / (
            max_tol - opt_high
        )

    out_mask = valid & ((arr < min_tol) | (arr > max_tol))
    si[out_mask] = base_min
    return si


def save_clean_geotiff(arr_2d, template_da, out_path):
    """Writes a 2D float32 GeoTIFF with explicit nodata=-9999.0 for transparent ArcGIS Pro display."""
    clean_arr = np.where(
        np.isnan(arr_2d) | (arr_2d < -1.0) | (arr_2d > 2.0),
        -9999.0,
        arr_2d,
    ).astype(np.float32)
    transform = template_da.rio.transform()
    height, width = clean_arr.shape
    with rasterio.open(
        out_path,
        mode="w",
        driver="GTiff",
        height=height,
        width=width,
        count=1,
        dtype="float32",
        crs="EPSG:4326",
        transform=transform,
        nodata=-9999.0,
    ) as dst:
        dst.write(clean_arr, 1)


# Broadcast static Bathymetry to 3D and compute the 3 Ecological Guild Bathymetry SIs (5th Parameter)
bathy_3d = np.broadcast_to(bathy_vals, (n_months, H, W))
# 1. Neritic Continental Shelf Guild (Kawakawa, Longtail, Frigate, Bullet): 10-200 m (Opt 20-150 m)
si_bathy_neritic = calc_trapezoid_si_3d(bathy_3d, 10.0, 20.0, 150.0, 200.0)
# 2. Epipelagic Oceanic Guild (Yellowfin, Skipjack, Bigeye Surface): 50-4000 m (Opt 100-3200 m; Sarangi et al., 2024)
si_bathy_oceanic = calc_trapezoid_si_3d(bathy_3d, 50.0, 100.0, 3200.0, 4000.0)
# 3. Mesopelagic Subsurface 155-200 m Guild (Bigeye Subsurface): 155-4000 m (Opt 200-3200 m; Syah 2020 & Istnaeni 2023)
si_bathy_mesopelagic = calc_trapezoid_si_3d(bathy_3d, 155.0, 200.0, 3200.0, 4000.0)

# ============================================================================================
# 5. DEFINE ALL 8 SPECIES-STATUM CONFIGURATIONS (FINAL VERIFIED ENVELOPES)
# ============================================================================================
SPECIES_CONFIGS = [
    {
        "folder": "01_Kawakawa_Neritic",
        "code": "Kawakawa",
        "title": "Kawakawa (Euthynnus affinis) - Neritic Shelf",
        "stratum": "surface",
        "bathy_si": si_bathy_neritic,
        "core_params": {
            "SST": (sst_surf_3d, 24.0, 26.9, 31.0, 34.0),
            "SSS": (sss_surf_3d, 28.0, 29.0, 34.0, 35.0),
            "CHL": (chl_surf_3d, 0.0, 0.19, 2.0, 3.0),
            "SSH": (ssh_surf_3d, 0.40, 0.60, 0.70, 0.80),
        },
        "aux_params": {
            "MLD": (mld_surf_3d, 10.0, 12.0, 35.0, 45.0),
            "VEL": (vel_surf_3d, 0.0, 0.05, 0.50, 0.80),
        },
    },
    {
        "folder": "02_Longtail_Tuna_Neritic",
        "code": "Longtail",
        "title": "Longtail Tuna (Thunnus tonggol) - Neritic Shelf",
        "stratum": "surface",
        "bathy_si": si_bathy_neritic,
        "core_params": {
            "SST": (sst_surf_3d, 28.0, 29.5, 30.0, 31.0),
            "SSS": (sss_surf_3d, 27.5, 32.4, 33.5, 34.0),
            "CHL": (chl_surf_3d, 0.0, 0.15, 1.0, 2.0),
            "SSH": (ssh_surf_3d, 0.40, 0.58, 0.60, 0.70),
        },
        "aux_params": {},
    },
    {
        "folder": "03_Frigate_Tuna_Neritic",
        "code": "Frigate",
        "title": "Frigate Tuna (Auxis thazard) - Neritic Shelf",
        "stratum": "surface",
        "bathy_si": si_bathy_neritic,
        "core_params": {
            "SST": (sst_surf_3d, 27.8, 29.79, 31.02, 32.2),
            "CHL": (chl_surf_3d, 0.06, 0.1252, 0.184, 0.25),
            "SSH": (ssh_surf_3d, 0.45, 0.6178, 0.8641, 1.05),
        },
        "aux_params": {},
    },
    {
        "folder": "04_Bullet_Tuna_Neritic",
        "code": "Bullet",
        "title": "Bullet Tuna (Auxis rochei) - Neritic Shelf",
        "stratum": "surface",
        "bathy_si": si_bathy_neritic,
        "core_params": {
            "SST": (sst_surf_3d, 29.0, 30.0, 31.0, 32.2),
            "SSS": (sss_surf_3d, 32.5, 33.5, 34.0, 34.5),
            "CHL": (chl_surf_3d, 0.10, 0.20, 0.80, 1.60),
            "SSH": (ssh_surf_3d, 0.58, 0.72, 0.74, 0.76),
        },
        "aux_params": {
            "VEL": (vel_surf_3d, 0.0, 0.0, 0.20, 0.55),
        },
    },
    {
        "folder": "05_Yellowfin_Tuna_Epipelagic",
        "code": "Yellowfin",
        "title": "Yellowfin Tuna (Thunnus albacares) - Epipelagic Oceanic",
        "stratum": "surface",
        "bathy_si": si_bathy_oceanic,
        "core_params": {
            "SST": (sst_surf_3d, 23.5, 26.5, 29.8, 32.2),
            "SSS": (sss_surf_3d, 32.1, 33.0, 34.3, 34.7),
            "CHL": (chl_surf_3d, 0.05, 0.10, 0.80, 4.00),
            "SSH": (ssh_surf_3d, 0.20, 0.33, 0.64, 0.90),
        },
        "aux_params": {},
    },
    {
        "folder": "06_Skipjack_Tuna_Epipelagic",
        "code": "Skipjack",
        "title": "Skipjack Tuna (Katsuwonus pelamis) - Epipelagic Oceanic",
        "stratum": "surface",
        "bathy_si": si_bathy_oceanic,
        "core_params": {
            "SST": (sst_surf_3d, 23.0, 26.0, 29.0, 31.0),
            "SSS": (sss_surf_3d, 32.0, 33.08, 34.50, 35.0),
            "CHL": (chl_surf_3d, 0.07, 0.094, 0.50, 0.60),
            "SSH": (ssh_surf_3d, 0.20, 0.34, 0.50, 0.68),
        },
        "aux_params": {
            "VEL": (vel_surf_3d, 0.09, 0.22, 0.40, 0.49),
        },
    },
    {
        "folder": "07a_Bigeye_Tuna_Surface_Skin",
        "code": "Bigeye_Surface",
        "title": "Bigeye Tuna (Thunnus obesus) - Epipelagic Skin Layer (Night)",
        "stratum": "surface",
        "bathy_si": si_bathy_oceanic,
        "core_params": {
            "SST": (sst_surf_3d, 24.5, 24.8, 28.7, 30.8),
            "CHL": (chl_surf_3d, 0.02, 0.05, 0.22, 0.46),
            "SSHA": (ssha_surf_3d, -0.20, -0.05, 0.15, 0.30),
        },
        "aux_params": {},
    },
    {
        "folder": "07b_Bigeye_Tuna_Subsurface_155_200m",
        "code": "Bigeye_Subsurface",
        "title": "Bigeye Tuna (Thunnus obesus) - Mesopelagic (155-200 m Depth)",
        "stratum": "subsurface",
        "bathy_si": si_bathy_mesopelagic,
        "core_params": {
            "SUB_TEMP": (temp_sub_3d, 12.0, 13.0, 18.0, 18.3),
            "SUB_SAL": (sal_sub_3d, 34.4, 34.5, 34.8, 35.1),
            "SUB_CHL": (chl_sub_3d, 0.015, 0.020, 0.070, 0.250),
            "SSH": (ssh_surf_3d, 0.45, 0.65, 0.70, 0.90),
        },
        "aux_params": {},
    },
]

# 4 Equal 3-Month Seasons per Cycle Year (June Y to May Y+1)
SEASONS = [
    ("1_Monsoon_JJA", [6, 7, 8]),  # Jun, Jul, Aug (3 mos)
    ("2_PostMonsoon_SON", [9, 10, 11]),  # Sep, Oct, Nov (3 mos)
    ("3_Winter_DJF", [12, 1, 2]),  # Dec (Y), Jan (Y+1), Feb (Y+1) (3 mos)
    ("4_PreMonsoon_MAM", [3, 4, 5]),  # Mar (Y+1), Apr (Y+1), May (Y+1) (3 mos)
]

# 6 Semi_Decadal Pentads (Each Pentad = 5 Continuous Cycle Years = 60 Months)
PENTADS = [
    ("P1_1996Jun_2001May", 1996, 2000),  # Cycle years 1996..2000
    ("P2_2001Jun_2006May", 2001, 2005),  # Cycle years 2001..2005
    ("P3_2006Jun_2011May", 2006, 2010),  # Cycle years 2006..2010
    ("P4_2011Jun_2016May", 2011, 2015),  # Cycle years 2011..2015
    ("P5_2016Jun_2021May", 2016, 2020),  # Cycle years 2016..2020
    ("P6_2021Jun_2026May", 2021, 2025),  # Cycle years 2021..2025
]

# ============================================================================================
# 6. EXECUTE 30-YEAR MODELING (STEP 1: 3-MO SEASONS -> STEP 2: 5-YR PENTADS)
# ============================================================================================
print("\n" + "=" * 95)
print(
    "STAGE 2: HIERARCHICAL SEASONAL (3-MO) -> 5-YEAR SEMI-DECADAL PENTAD HSI MODELING"
)
print("\n" + "=" * 95)

master_pentad_seasonal_overview = []
master_pentad_overall_overview = []

for cfg in SPECIES_CONFIGS:
    sp_code = cfg["code"]
    sp_dir = OUT_ROOT / cfg["folder"]
    print(f"\n---> Processing {cfg['title']}...")

    dir_clim = sp_dir / "01_Climatology_30Yr_1996Jun_2026May"
    dir_pentad_seasonal = sp_dir / "02A_SemiDecadal_Pentads_By_Season"
    dir_pentad_overall = sp_dir / "02B_SemiDecadal_Pentads_Overall"
    dir_annual_seasons = sp_dir / "03A_Annual_Seasons_120Maps"
    dir_annual_cycles = sp_dir / "03B_Annual_Cycles_30Maps"
    dir_csv = sp_dir / "04_Summary_CSVs"
    for d in [
        dir_clim,
        dir_pentad_seasonal,
        dir_pentad_overall,
        dir_annual_seasons,
        dir_annual_cycles,
        dir_csv,
    ]:
        d.mkdir(parents=True, exist_ok=True)

    active_params = dict(cfg["core_params"])
    if not USE_STRICT_5_CORE_PARAMS and cfg["aux_params"]:
        active_params.update(cfg["aux_params"])

    # Combine Suitability Indices (including Bathymetry SI as 5th Parameter)
    si_list = [cfg["bathy_si"]]
    for p_name, (arr_3d, v1, v2, v3, v4) in active_params.items():
        si_3d = calc_trapezoid_si_3d(arr_3d, v1, v2, v3, v4)
        si_list.append(si_3d)

    n_params = len(si_list)
    print(
        f"        Combining {n_params} Suitability Indices ({list(active_params.keys())} + BATHY)..."
    )

    hsi_arith_3d = np.sum(si_list, axis=0) / float(n_params)
    hsi_geom_3d = np.prod(si_list, axis=0) ** (1.0 / float(n_params))

    if cfg["stratum"] == "subsurface":
        valid_mask_3d = (
            ~np.isnan(bathy_3d)
            & (bathy_3d >= 155.0)
            & ~np.isnan(temp_sub_3d)
            & ~np.isnan(chl_sub_3d)
        )
    else:
        valid_mask_3d = (
            ~np.isnan(bathy_3d) & ~np.isnan(sst_surf_3d) & ~np.isnan(chl_surf_3d)
        )

    hsi_arith_3d = np.where(valid_mask_3d, hsi_arith_3d, np.nan)
    hsi_geom_3d = np.where(valid_mask_3d, hsi_geom_3d, np.nan)
    hsi_diff_3d = hsi_arith_3d - hsi_geom_3d

    def save_trio_and_stats(arith_2d, geom_2d, out_folder, prefix, meta_dict):
        """Saves Arith, Geom, Diff GeoTIFFs and returns summary statistics dictionary."""
        diff_2d = arith_2d - geom_2d
        save_clean_geotiff(
            arith_2d,
            master_template,
            out_folder / f"{sp_code}_Arith_{prefix}.tif",
        )
        save_clean_geotiff(
            geom_2d,
            master_template,
            out_folder / f"{sp_code}_Geom_{prefix}.tif",
        )
        save_clean_geotiff(
            diff_2d,
            master_template,
            out_folder / f"{sp_code}_Diff_{prefix}.tif",
        )
        valid_px = int(np.sum(~np.isnan(geom_2d)))
        row = dict(meta_dict)
        row.update(
            {
                "HSI_Arith_Min": round(float(np.nanmin(arith_2d)), 3),
                "HSI_Arith_Max": round(float(np.nanmax(arith_2d)), 3),
                "HSI_Arith_Mean": round(float(np.nanmean(arith_2d)), 3),
                "HSI_Arith_SD": round(float(np.nanstd(arith_2d)), 3),
                "HSI_Geom_Min": round(float(np.nanmin(geom_2d)), 3),
                "HSI_Geom_Max": round(float(np.nanmax(geom_2d)), 3),
                "HSI_Geom_Mean": round(float(np.nanmean(geom_2d)), 3),
                "HSI_Geom_SD": round(float(np.nanstd(geom_2d)), 3),
                "Diff_Mean": round(float(np.nanmean(diff_2d)), 3),
                "High_Suit_Arith_Pct (>0.7)": round(
                    float(np.sum(arith_2d > 0.70) / valid_px * 100), 2
                ),
                "High_Suit_Geom_Pct (>0.7)": round(
                    float(np.sum(geom_2d > 0.70) / valid_px * 100), 2
                ),
            }
        )
        return row

    # ----------------------------------------------------------------------------------------
    # STEP 1: COMPUTE ANNUAL SEASONAL MAPS BY AVERAGING 3 MONTHS PER SEASON
    # (30 Cycle Years x 4 Seasons = 120 Seasonal Maps per Species)
    # ----------------------------------------------------------------------------------------
    annual_season_arith = {}  # (cycle_yr, season_label) -> 2D array
    annual_season_geom = {}
    annual_season_records = []
    annual_cycle_records = []

    for cy in range(1996, 2026):
        cy_label = f"{cy}_{cy + 1}"
        cy_season_arith_list = []
        cy_season_geom_list = []

        for s_label, m_list in SEASONS:
            # Select the exact 3 months belonging to Cycle Year 'cy' and Season 's_label'
            s_mask = (cycle_years_arr == cy) & np.isin(cal_months_arr, m_list)
            # Divide by month count (3 months)
            s_arith_2d = np.nanmean(hsi_arith_3d[s_mask], axis=0)
            s_geom_2d = np.nanmean(hsi_geom_3d[s_mask], axis=0)

            annual_season_arith[(cy, s_label)] = s_arith_2d
            annual_season_geom[(cy, s_label)] = s_geom_2d
            cy_season_arith_list.append(s_arith_2d)
            cy_season_geom_list.append(s_geom_2d)

            stat_row = save_trio_and_stats(
                s_arith_2d,
                s_geom_2d,
                dir_annual_seasons,
                f"Cycle_{cy_label}_{s_label}",
                {
                    "Cycle_Year": cy_label,
                    "Season": s_label,
                    "Months_Count": int(np.sum(s_mask)),
                },
            )
            annual_season_records.append(stat_row)

        # Save Annual Cycle Map (average of the 4 seasonal maps in Cycle Year cy)
        cy_arith_2d = np.nanmean(cy_season_arith_list, axis=0)
        cy_geom_2d = np.nanmean(cy_season_geom_list, axis=0)
        cy_row = save_trio_and_stats(
            cy_arith_2d,
            cy_geom_2d,
            dir_annual_cycles,
            f"AnnualCycle_{cy_label}",
            {
                "Cycle_Year": cy_label,
                "Span": f"{cy}-06 to {cy + 1}-05",
            },
        )
        annual_cycle_records.append(cy_row)

    pd.DataFrame(annual_season_records).to_csv(
        dir_csv / f"{sp_code}_Annual_120_Seasons_Summary.csv", index=False
    )
    pd.DataFrame(annual_cycle_records).to_csv(
        dir_csv / f"{sp_code}_Annual_30_Cycles_Summary.csv", index=False
    )

    # ----------------------------------------------------------------------------------------
    # STEP 2: COMPUTE 5-YEAR SEMI-DECADAL PENTAD MAPS BY AVERAGING 5 ANNUAL SEASON MAPS
    # (6 Pentads x 4 Seasons = 24 Seasonal Pentad Maps + 6 Overall Pentad Maps)
    # ----------------------------------------------------------------------------------------
    pentad_seasonal_records = []
    pentad_overall_records = []

    for p_label, cy_start, cy_end in PENTADS:
        p_season_arith_maps = []
        p_season_geom_maps = []

        for s_label, _ in SEASONS:
            # Sum the 5 yearly seasonal maps in this pentad and divide by 5
            five_yr_arith_stack = [
                annual_season_arith[(cy, s_label)] for cy in range(cy_start, cy_end + 1)
            ]
            five_yr_geom_stack = [
                annual_season_geom[(cy, s_label)] for cy in range(cy_start, cy_end + 1)
            ]

            p_s_arith_2d = np.nanmean(five_yr_arith_stack, axis=0)
            p_s_geom_2d = np.nanmean(five_yr_geom_stack, axis=0)

            p_season_arith_maps.append(p_s_arith_2d)
            p_season_geom_maps.append(p_s_geom_2d)

            ps_row = save_trio_and_stats(
                p_s_arith_2d,
                p_s_geom_2d,
                dir_pentad_seasonal,
                f"{p_label}_{s_label}",
                {
                    "Pentad": p_label,
                    "Season": s_label,
                    "Years_Averaged": 5,
                },
            )
            pentad_seasonal_records.append(ps_row)
            master_pentad_seasonal_overview.append(
                {
                    "Species": sp_code,
                    "Pentad": p_label,
                    "Season": s_label,
                    "Geom_Mean": ps_row["HSI_Geom_Mean"],
                    "Geom_Max": ps_row["HSI_Geom_Max"],
                    "Geom_PFZ_Pct (>0.7)": ps_row["High_Suit_Geom_Pct (>0.7)"],
                    "Arith_PFZ_Pct (>0.7)": ps_row["High_Suit_Arith_Pct (>0.7)"],
                }
            )

        # Overall 5-Year Pentad Map (Average of the 4 Seasonal Pentad Maps = 60 months)
        p_overall_arith_2d = np.nanmean(p_season_arith_maps, axis=0)
        p_overall_geom_2d = np.nanmean(p_season_geom_maps, axis=0)
        po_row = save_trio_and_stats(
            p_overall_arith_2d,
            p_overall_geom_2d,
            dir_pentad_overall,
            f"{p_label}_Overall",
            {"Pentad": p_label, "Months_Averaged": 60},
        )
        pentad_overall_records.append(po_row)
        master_pentad_overall_overview.append(
            {
                "Species": sp_code,
                "Pentad": p_label,
                "Geom_Mean": po_row["HSI_Geom_Mean"],
                "Geom_Max": po_row["HSI_Geom_Max"],
                "Geom_PFZ_Pct (>0.7)": po_row["High_Suit_Geom_Pct (>0.7)"],
                "Arith_PFZ_Pct (>0.7)": po_row["High_Suit_Arith_Pct (>0.7)"],
            }
        )

    pd.DataFrame(pentad_seasonal_records).to_csv(
        dir_csv / f"{sp_code}_SemiDecadal_Pentads_By_Season_Summary.csv",
        index=False,
    )
    pd.DataFrame(pentad_overall_records).to_csv(
        dir_csv / f"{sp_code}_SemiDecadal_Pentads_Overall_Summary.csv",
        index=False,
    )

    # ----------------------------------------------------------------------------------------
    # STEP 3: EXPORT 30-YEAR CLIMATOLOGY (OVERALL + 4 SEASONAL ACROSS ALL 30 YEARS)
    # ----------------------------------------------------------------------------------------
    clim_records = []
    for s_label, _ in SEASONS:
        all_30_s_arith = [
            annual_season_arith[(cy, s_label)] for cy in range(1996, 2026)
        ]
        all_30_s_geom = [annual_season_geom[(cy, s_label)] for cy in range(1996, 2026)]
        c_s_row = save_trio_and_stats(
            np.nanmean(all_30_s_arith, axis=0),
            np.nanmean(all_30_s_geom, axis=0),
            dir_clim,
            f"30Yr_SeasonClim_{s_label}",
            {
                "Climatology_Period": f"30Yr_{s_label}",
                "Years_Averaged": 30,
            },
        )
        clim_records.append(c_s_row)

    c_overall_row = save_trio_and_stats(
        np.nanmean(hsi_arith_3d, axis=0),
        np.nanmean(hsi_geom_3d, axis=0),
        dir_clim,
        "30Yr_Overall_1996Jun_2026May",
        {
            "Climatology_Period": "30Yr_Overall_1996Jun_2026May",
            "Years_Averaged": 30,
        },
    )
    clim_records.append(c_overall_row)
    pd.DataFrame(clim_records).to_csv(
        dir_csv / f"{sp_code}_30Yr_Climatology_Summary.csv", index=False
    )

    # ----------------------------------------------------------------------------------------
    # STEP 4: FULL 360-MONTH STATISTICAL CSV
    # ----------------------------------------------------------------------------------------
    if EXPORT_ALL_360_MONTHLY_TIFS:
        dir_monthly = sp_dir / "05_Monthly_360_TIFs"
        dir_monthly.mkdir(parents=True, exist_ok=True)

    monthly_records = []
    for idx, m_str in enumerate(month_strs):
        m_mask = valid_mask_3d[idx]
        valid_px = int(np.sum(m_mask))
        a_slice = hsi_arith_3d[idx]
        g_slice = hsi_geom_3d[idx]
        d_slice = hsi_diff_3d[idx]

        if EXPORT_ALL_360_MONTHLY_TIFS:
            save_clean_geotiff(
                a_slice,
                master_template,
                dir_monthly / f"{sp_code}_Arith_{m_str}.tif",
            )
            save_clean_geotiff(
                g_slice,
                master_template,
                dir_monthly / f"{sp_code}_Geom_{m_str}.tif",
            )
            save_clean_geotiff(
                d_slice,
                master_template,
                dir_monthly / f"{sp_code}_Diff_{m_str}.tif",
            )

        t_arr = (
            temp_sub_3d[idx][m_mask]
            if cfg["stratum"] == "subsurface"
            else sst_surf_3d[idx][m_mask]
        )
        s_arr = (
            sal_sub_3d[idx][m_mask]
            if cfg["stratum"] == "subsurface"
            else sss_surf_3d[idx][m_mask]
        )
        c_arr = (
            chl_sub_3d[idx][m_mask]
            if cfg["stratum"] == "subsurface"
            else chl_surf_3d[idx][m_mask]
        )
        h_arr = ssh_surf_3d[idx][m_mask]
        mld_arr = mld_surf_3d[idx][m_mask]
        vel_arr = vel_surf_3d[idx][m_mask]

        cm = int(cal_months_arr[idx])
        s_tag = (
            "1_Monsoon_JJA"
            if cm in (6, 7, 8)
            else (
                "2_PostMonsoon_SON"
                if cm in (9, 10, 11)
                else ("3_Winter_DJF" if cm in (12, 1, 2) else "4_PreMonsoon_MAM")
            )
        )

        monthly_records.append(
            {
                "Month": m_str,
                "Cal_Year": int(cal_years_arr[idx]),
                "Cycle_Year": f"{cycle_years_arr[idx]}_{cycle_years_arr[idx] + 1}",
                "Cal_Month": cm,
                "Season": s_tag,
                "Temp_Mean_C": round(float(np.nanmean(t_arr)), 2),
                "Temp_SD_C": round(float(np.nanstd(t_arr)), 2),
                "Sal_Mean_PSU": round(float(np.nanmean(s_arr)), 2),
                "Sal_SD_PSU": round(float(np.nanstd(s_arr)), 2),
                "Chl_Mean_mg_m3": round(float(np.nanmean(c_arr)), 3),
                "Chl_SD_mg_m3": round(float(np.nanstd(c_arr)), 3),
                "SSH_Mean_m": round(float(np.nanmean(h_arr)), 3),
                "SSH_SD_m": round(float(np.nanstd(h_arr)), 3),
                "MLD_Mean_m": round(float(np.nanmean(mld_arr)), 2),
                "Vel_Mean_m_s": round(float(np.nanmean(vel_arr)), 3),
                "HSI_Arith_Mean": round(float(np.nanmean(a_slice)), 3),
                "HSI_Arith_Max": round(float(np.nanmax(a_slice)), 3),
                "HSI_Geom_Mean": round(float(np.nanmean(g_slice)), 3),
                "HSI_Geom_Max": round(float(np.nanmax(g_slice)), 3),
                "Diff_Mean": round(float(np.nanmean(d_slice)), 3),
                "High_Suit_Arith_Pct (>0.7)": round(
                    float(np.sum(a_slice > 0.70) / valid_px * 100), 2
                ),
                "High_Suit_Geom_Pct (>0.7)": round(
                    float(np.sum(g_slice > 0.70) / valid_px * 100), 2
                ),
            }
        )

    pd.DataFrame(monthly_records).to_csv(
        dir_csv / f"{sp_code}_Monthly_360_Summary.csv", index=False
    )
    print(
        f"        [DONE] Saved 555 composite GeoTIFFs (30-Yr Clim, 24 Seasonal Pentads, 6 Overall Pentads, 120 Annual Seasons, 30 Annual Cycles) & 6 CSVs to: {sp_dir.name}"
    )

# Save Master Cross-Species Semi-Decadal Pentad Tables
df_master_seasonal = pd.DataFrame(master_pentad_seasonal_overview)
df_master_seasonal.to_csv(
    OUT_ROOT / "Master_All_Species_Seasonal_Pentads_1996Jun_2026May.csv",
    index=False,
)

df_master_overall = pd.DataFrame(master_pentad_overall_overview)
df_master_overall.to_csv(
    OUT_ROOT / "Master_All_Species_Overall_Pentads_1996Jun_2026May.csv",
    index=False,
)

print("\n" + "=" * 95)
print(
    "MASTER 5-YEAR SEMI-DECADAL PENTAD OVERVIEW ACROSS ALL 8 TUNA STRATA (JUNE 1996 - MAY 2026):"
)
print("=" * 95)
print(df_master_overall.to_string(index=False))
print(f"\nAll outputs saved under: {OUT_ROOT}")
