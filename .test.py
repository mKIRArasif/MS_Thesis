# ==============================================================================
# MASTER 30-YEAR (1996-2025) MULTI-SPECIES TUNA HSI PIPELINE (BANGLADESH EEZ)
# Pure Literature-Verified Oceanographic Edition (No Unverified Bathymetry SIs)
# Computes 360-Month, Annual, Seasonal, & 6 Semi-Decadal (Pentad) Composites
# ==============================================================================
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

# ==============================================================================
# 0. PIPELINE CONFIGURATION TOGGLES
# ==============================================================================
# True (Recommended): Standardized 4 Core Oceanographic Params (Temp, Sal, Chl-a, SSH/SSHA)
# False: Also includes auxiliary MLD and Current Velocity (VEL) where reported
USE_STRICT_CORE_PARAMS = True

# Set True only if you also want all 360 individual monthly GeoTIFFs per species (8,640 extra files)
EXPORT_ALL_360_MONTHLY_TIFS = False

# ==============================================================================
# 1. FILE PATHS (Pointing to your 'main' directory)
# ==============================================================================
MAIN_DIR = Path(r"C:\Users\ashik\Downloads\Thesis - Geofiles\main")

EEZ_PATH = MAIN_DIR / "01_Boundary" / "Bangladesh_EEZ.shp"
BATHY_PATH = MAIN_DIR / "02_Bathymetry" / "Bathymetry_m.tif"

PHY_SURF_PATH = MAIN_DIR / "03_Copernicus_Phy" / "CMEMS_Phy_Surface_1996_2025.nc"
PHY_SUB_PATH = (
    MAIN_DIR / "03_Copernicus_Phy" / "CMEMS_Phy_Subsurface_155_200m_1996_2025.nc"
)

CHL_MOD_SURF_PATH = (
    MAIN_DIR / "04_GlobColour_Chl" / "CMEMS_Chl_ModelSurface_1996_1997.nc"
)
CHL_SAT_SURF_PATH = MAIN_DIR / "04_GlobColour_Chl" / "CMEMS_Chl_Sat4km_1997_2025.nc"
CHL_SUB_PATH = (
    MAIN_DIR / "04_GlobColour_Chl" / "CMEMS_Chl_Subsurface_155_200m_1996_2025.nc"
)

OUT_ROOT = MAIN_DIR / "05_Outputs_1996_2025"
OUT_ROOT.mkdir(parents=True, exist_ok=True)

# ==============================================================================
# 2. LOAD EEZ BOUNDARY & BUILD MASTER 4KM SPATIAL TEMPLATE
# ==============================================================================
print("=" * 90)
print("STAGE 1: LOADING BOUNDARY & ALIGNING 360 MONTHS (1996-2025) TO 4KM MASTER GRID")
print("=" * 90)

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

# 2D Master 4km Template
master_template = chl_sat_clipped.isel(time=0, drop=True)
H, W = master_template.shape

# Align GEBCO Bathymetry strictly as a physical ocean/depth mask (NOT used as an SI variable!)
print("Aligning GEBCO Bathymetry for physical ocean domain masking...")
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
bathy_3d = np.broadcast_to(bathy_vals, (360, H, W))

# ==============================================================================
# 3. PRE-ALIGN ALL 360 MONTHLY ENVIRONMENTAL GRIDS INTO RAM (ONCE FOR ALL SPECIES)
# ==============================================================================
ds_phy_surf = xr.open_dataset(PHY_SURF_PATH)
ds_phy_sub = xr.open_dataset(PHY_SUB_PATH)
ds_chl_mod = xr.open_dataset(CHL_MOD_SURF_PATH)
ds_chl_sub = xr.open_dataset(CHL_SUB_PATH)

dates_pd = pd.to_datetime(ds_phy_surf["time"].values)
month_strs = dates_pd.strftime("%Y-%m").values
years_arr = dates_pd.year.values
cal_months_arr = dates_pd.month.values
n_months = len(month_strs)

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
    """Takes a 2D xarray slice (lat/lon), assigns CRS, and bilinearly matches the 4km template."""
    if "longitude" in da_2d.dims or "longitude" in da_2d.coords:
        da_2d = da_2d.rename({"longitude": "x", "latitude": "y"})
    da_2d = da_2d.rio.write_crs("EPSG:4326")
    matched = da_2d.rio.reproject_match(
        master_template, resampling=Resampling.bilinear
    ).values
    return np.where(np.abs(matched) < 1e10, matched, np.nan).astype(np.float32)


print(f"Aligning {n_months} monthly slices (1996-01 to 2025-12) to 4km master grid...")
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

    # 2. Surface Chlorophyll-a (1996-01..1997-08 from Model; 1997-09..2025-12 from 4km Satellite)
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

    # 3. Subsurface (155-200m) Physics & Chlorophyll for Bigeye Mesopelagic Stratum
    p_sub = ds_phy_sub.isel(time=idx).mean(dim="depth", skipna=True)
    temp_sub_3d[idx] = reproject_slice_to_4km(p_sub["thetao"])
    sal_sub_3d[idx] = reproject_slice_to_4km(p_sub["so"])

    c_sub = ds_chl_sub.isel(time=idx).mean(dim="depth", skipna=True)
    chl_sub_3d[idx] = reproject_slice_to_4km(c_sub["chl"])

    if (idx + 1) % 60 == 0 or idx == n_months - 1:
        print(f"  Aligned {idx + 1}/{n_months} months (through {m_str})")

# Compute Sea Surface Height Anomaly (SSHA) relative to the 30-year (1996-2025) pixel-wise mean
ssh_30yr_mean = np.nanmean(ssh_surf_3d, axis=0, keepdims=True)
ssha_surf_3d = ssh_surf_3d - ssh_30yr_mean


# ==============================================================================
# 4. TRAPEZOIDAL SUITABILITY & GEOTIFF EXPORT HELPERS
# ==============================================================================
def calc_trapezoid_si_3d(arr, v1, v2, v3, v4, base_min=0.1):
    """Vectorized 3D trapezoidal Suitability Index (SI) calculator [0.1 - 1.0]."""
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


# ==============================================================================
# 5. DEFINE ALL 8 SPECIES-STRATUM CONFIGURATIONS (PURE OCEANOGRAPHIC V2 BOUNDS)
# ==============================================================================
SPECIES_CONFIGS = [
    {
        "folder": "01_Kawakawa_Neritic",
        "code": "Kawakawa",
        "title": "Kawakawa (Euthynnus affinis) - Neritic Shelf",
        "stratum": "surface",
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
        "title": "Bigeye Tuna (Thunnus obesus) - Mesopelagic (155-200m Depth)",
        "stratum": "subsurface",
        "core_params": {
            "SUB_TEMP": (temp_sub_3d, 12.0, 13.0, 18.0, 18.3),
            "SUB_SAL": (sal_sub_3d, 34.4, 34.5, 34.8, 35.1),
            "SUB_CHL": (chl_sub_3d, 0.015, 0.020, 0.070, 0.250),
            "SSH": (ssh_surf_3d, 0.45, 0.65, 0.70, 0.90),
        },
        "aux_params": {},
    },
]

# Define the 6 Semi-Decadal Pentads instructed by Co-Supervisor
PENTADS = [
    ("1996_2000", 1996, 2000),
    ("2001_2005", 2001, 2005),
    ("2006_2010", 2006, 2010),
    ("2011_2015", 2011, 2015),
    ("2016_2020", 2016, 2020),
    ("2021_2025", 2021, 2025),
]

# Define the 4 Bay of Bengal Monsoon Seasons
SEASONS = [
    ("01_Winter_DJF", [12, 1, 2]),
    ("02_PreMonsoon_MAM", [3, 4, 5]),
    ("03_SWMonsoon_JJAS", [6, 7, 8, 9]),
    ("04_PostMonsoon_ON", [10, 11]),
]

# ==============================================================================
# 6. EXECUTE 30-YEAR MODELING FOR ALL 8 SPECIES-STRATUM CONFIGURATIONS
# ==============================================================================
print("\n" + "=" * 90)
mode_label = (
    "PURE CORE OCEANOGRAPHIC PARAMS"
    if USE_STRICT_CORE_PARAMS
    else "ALL OCEANOGRAPHIC PARAMS (INCL. MLD/VEL)"
)
print(f"STAGE 2: COMPUTING 30-YEAR HSI, PENTADS, & CLIMATOLOGIES [{mode_label}]")
print("=" * 90)

master_pentad_overview = []

for cfg in SPECIES_CONFIGS:
    sp_code = cfg["code"]
    sp_dir = OUT_ROOT / cfg["folder"]
    print(f"\n---> Processing {cfg['title']}...")

    dir_clim = sp_dir / "01_Climatology_30Yr_1996_2025"
    dir_pentad = sp_dir / "02_Semi_Decadal_Pentads"
    dir_season = sp_dir / "03_Seasonal_Climatology_30Yr"
    dir_annual = sp_dir / "04_Annual_Composites"
    dir_csv = sp_dir / "05_Summary_CSVs"
    for d in [dir_clim, dir_pentad, dir_season, dir_annual, dir_csv]:
        d.mkdir(parents=True, exist_ok=True)

    # Assemble active oceanographic parameter dictionary (No unverified Bathymetry SI!)
    active_params = dict(cfg["core_params"])
    if not USE_STRICT_CORE_PARAMS and cfg["aux_params"]:
        active_params.update(cfg["aux_params"])

    si_list = []
    for p_name, (arr_3d, v1, v2, v3, v4) in active_params.items():
        si_3d = calc_trapezoid_si_3d(arr_3d, v1, v2, v3, v4)
        si_list.append(si_3d)

    n_params = len(si_list)
    print(
        f"     Combining {n_params} Verified Oceanographic SIs: {list(active_params.keys())}..."
    )

    hsi_arith_3d = np.sum(si_list, axis=0) / float(n_params)
    hsi_geom_3d = np.prod(si_list, axis=0) ** (1.0 / float(n_params))

    # Apply valid ocean mask (for subsurface 155-200m Bigeye, mask where seafloor < 155m)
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

    def export_trio(idx_mask, out_folder, prefix):
        arith_2d = np.nanmean(hsi_arith_3d[idx_mask], axis=0)
        geom_2d = np.nanmean(hsi_geom_3d[idx_mask], axis=0)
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
        valid_px = np.sum(~np.isnan(geom_2d))
        return {
            "Period": prefix,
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

    # 1. Export 30-Year Overall Climatology (1996-2025)
    all_mask = np.ones(n_months, dtype=bool)
    clim_stats = export_trio(all_mask, dir_clim, "Climatology_1996_2025")

    # 2. Export 6 Semi-Decadal Pentads (1996-2000 ... 2021-2025)
    pentad_records = []
    for p_label, y_start, y_end in PENTADS:
        p_mask = (years_arr >= y_start) & (years_arr <= y_end)
        p_stat = export_trio(p_mask, dir_pentad, f"Pentad_{p_label}")
        pentad_records.append(p_stat)
        master_pentad_overview.append(
            {
                "Species": sp_code,
                "Pentad": p_label,
                "Geom_Mean": p_stat["HSI_Geom_Mean"],
                "Geom_Max": p_stat["HSI_Geom_Max"],
                "Geom_PFZ_Pct (>0.7)": p_stat["High_Suit_Geom_Pct (>0.7)"],
                "Arith_PFZ_Pct (>0.7)": p_stat["High_Suit_Arith_Pct (>0.7)"],
            }
        )
    pd.DataFrame(pentad_records).to_csv(
        dir_csv / f"{sp_code}_SemiDecadal_Pentads_Summary.csv", index=False
    )

    # 3. Export 4 Monsoon Seasonal Climatologies + 12 Calendar-Month Climatologies (1996-2025)
    season_records = []
    for s_label, m_list in SEASONS:
        s_mask = np.isin(cal_months_arr, m_list)
        s_stat = export_trio(s_mask, dir_season, f"Season_{s_label}")
        season_records.append(s_stat)
    for cal_m in range(1, 13):
        cm_mask = cal_months_arr == cal_m
        cm_stat = export_trio(cm_mask, dir_season, f"MonthClim_{cal_m:02d}")
        season_records.append(cm_stat)
    pd.DataFrame(season_records).to_csv(
        dir_csv / f"{sp_code}_Seasonal_Climatology_Summary.csv", index=False
    )

    # 4. Export 30 Annual Composites (1996 to 2025)
    annual_records = []
    for yr in range(1996, 2026):
        yr_mask = years_arr == yr
        yr_stat = export_trio(yr_mask, dir_annual, f"Annual_{yr}")
        annual_records.append(yr_stat)
    pd.DataFrame(annual_records).to_csv(
        dir_csv / f"{sp_code}_Annual_30Yr_Summary.csv", index=False
    )

    # 5. Build Full 360-Month Statistical CSV (including MLD and Current Velocity diagnostics)
    if EXPORT_ALL_360_MONTHLY_TIFS:
        dir_monthly = sp_dir / "06_Monthly_360_TIFs"
        dir_monthly.mkdir(parents=True, exist_ok=True)

    monthly_records = []
    for idx, m_str in enumerate(month_strs):
        m_mask = valid_mask_3d[idx]
        valid_px = np.sum(m_mask)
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

        monthly_records.append(
            {
                "Month": m_str,
                "Year": int(years_arr[idx]),
                "Cal_Month": int(cal_months_arr[idx]),
                "Temp_Min_C": round(float(np.nanmin(t_arr)), 2),
                "Temp_Max_C": round(float(np.nanmax(t_arr)), 2),
                "Temp_Mean_C": round(float(np.nanmean(t_arr)), 2),
                "Temp_SD_C": round(float(np.nanstd(t_arr)), 2),
                "Sal_Min_PSU": round(float(np.nanmin(s_arr)), 2),
                "Sal_Max_PSU": round(float(np.nanmax(s_arr)), 2),
                "Sal_Mean_PSU": round(float(np.nanmean(s_arr)), 2),
                "Sal_SD_PSU": round(float(np.nanstd(s_arr)), 2),
                "Chl_Min_mg_m3": round(float(np.nanmin(c_arr)), 3),
                "Chl_Max_mg_m3": round(float(np.nanmax(c_arr)), 3),
                "Chl_Mean_mg_m3": round(float(np.nanmean(c_arr)), 3),
                "Chl_SD_mg_m3": round(float(np.nanstd(c_arr)), 3),
                "SSH_Min_m": round(float(np.nanmin(h_arr)), 3),
                "SSH_Max_m": round(float(np.nanmax(h_arr)), 3),
                "SSH_Mean_m": round(float(np.nanmean(h_arr)), 3),
                "SSH_SD_m": round(float(np.nanstd(h_arr)), 3),
                "MLD_Mean_m": round(float(np.nanmean(mld_arr)), 2),
                "Vel_Mean_m_s": round(float(np.nanmean(vel_arr)), 3),
                "HSI_Arith_Min": round(float(np.nanmin(a_slice)), 3),
                "HSI_Arith_Max": round(float(np.nanmax(a_slice)), 3),
                "HSI_Arith_Mean": round(float(np.nanmean(a_slice)), 3),
                "HSI_Arith_SD": round(float(np.nanstd(a_slice)), 3),
                "HSI_Geom_Min": round(float(np.nanmin(g_slice)), 3),
                "HSI_Geom_Max": round(float(np.nanmax(g_slice)), 3),
                "HSI_Geom_Mean": round(float(np.nanmean(g_slice)), 3),
                "HSI_Geom_SD": round(float(np.nanstd(g_slice)), 3),
                "Diff_Min": round(float(np.nanmin(d_slice)), 3),
                "Diff_Max": round(float(np.nanmax(d_slice)), 3),
                "Diff_Mean": round(float(np.nanmean(d_slice)), 3),
                "Diff_SD": round(float(np.nanstd(d_slice)), 3),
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
    print(f"     [DONE] Saved 171 composite GeoTIFFs & 4 CSV tables to: {sp_dir.name}")

# Save Master Cross-Species Semi-Decadal Pentad Comparison Table
df_master_pentads = pd.DataFrame(master_pentad_overview)
master_csv_path = OUT_ROOT / "Master_All_Species_SemiDecadal_Pentads_1996_2025.csv"
df_master_pentads.to_csv(master_csv_path, index=False)

print("\n" + "=" * 90)
print("MASTER SEMI-DECADAL (PENTAD) OVERVIEW ACROSS ALL 8 TUNA STRATA (1996-2025):")
print("=" * 90)
print(df_master_pentads.to_string(index=False))
print(f"\nAll 1,368 GeoTIFFs and 33 CSV tables saved under: {OUT_ROOT}")
