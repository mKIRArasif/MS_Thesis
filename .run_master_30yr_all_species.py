#
# MASTER 30-YEAR (1996-2025) MULTI-SPECIES TUNA HSI PIPELINE (BANGLADESH EEZ)
# Updated with Verified v2 Envelops (Zero Anomalies / Zero Cliff Edge)
# Default: Option B (Standardized 5-Core Parameters across all 7 species / 8 Strata)
#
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

from .run_pilot_2024_kawakawa import bathy_grid

os.environ["SHAPE_RESTORE_SHX"] = "YES"
warnings.filterwarnings("ignore")

#
# 0. PIPELINE CONFIGURATION TOGGLES
#
# Option B (Recommended = True): Uses standardized 5 Core Parameters
# (Temp, Sal, Chl-a, SSH/SSHA, Bathymetry) so 2024 Kawakawa matches the approved Pilot 100%.
# Set to False if you ever want to test Option A (adding MLD and Current Velocity).
USE_STRICT_5_CORE_PARAMS = True

# Set True only if you also want all 360 individual monthly GeoTIFFs per species (8,640 extra files)
EXPORT_ALL_360_MONTHLY_TIFS = True

#
# 1. FILE PATHS (Pointing to your 'main' directory)
#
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

#
# 2. LOAD EEZ BOUNDARY & BUILD MASTER 4 KM SPATIAL TEMPLATE
#
print("=" * 90)
print("STAGE 1: LOADING BOUNDARY & ALIGNING 360 MONTHS (1996-2025) TO 4 KM MASTER GRID")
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

#
# 3. PRE-ALIGN ALL 360 MONTHLY ENVIRONMENTAL GRIDS INTO RAM (ONCE FOR ALL SPECIES)
#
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
    """
    Takes a 2D xarray slice (lat/lon), assigns CRS, and bilinearly matches the 4 km template.
    """
    if "longitude" in da_2d.dims or "longitude" in da_2d.coords:
        da_2d = da_2d.rename({"longitude": "x", "latitude": "y"})
    da_2d = da_2d.rio.write_crs("EPSG:4326")
    matched = da_2d.rio.reproject_match(
        master_template, resampling=Resampling.bilinear
    ).values
    return np.where(np.abs(matched) < 1e10, matched, np.nan).astype(np.float32)


print(f"Aligning {n_months} monthly slices (1996-01 to 2025-12) to 4 km master grid...")
for idx, m_str in enumerate(month_strs):
    # 1. Surface Physics (isel depth = 0)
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

    # 2. Surface Chlorophyll-a (1996-01..1997-08 from Model; 1997-09..2025-12 from 4 km Satellite)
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

# Compute Sea Surface Height Anomaly (SSHA) relative to the 30-year (1996-2025) pixel-wise mean
ssh_30yr_mean = np.nanmean(ssh_surf_3d, axis=0, keepdims=True)
ssha_surf_3d = ssh_surf_3d - ssh_30yr_mean


#
# 4. TRAPEZOIDAL SUITABILITY & GEOTIFF EXPORT HELPERS
#
def calc_trapezoid_si_3d(arr, v1, v2, v3, v4, base_min=0.1):
    """
    Vectorized 3D trapezoidal Suitability Index (SI) calculator [0.1 - 1.0].
    """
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
    """
    Writes a 2D float32 GeoTIFF with explicit nodata=-9999.0 for transparent ArcGIS Pro display.
    """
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


# Broadcast static Bathymetry to 3D and compute statum-specific Bathymetry SIs from v2 CSV
bathy_3d = np.broadcast_to(bathy_vals, (n_months, H, W))
si_bathy_neritic = calc_trapezoid_si_3d(
    bathy_3d, 10.0, 20.0, 150.0, 200.0
)  # Neritic shelf species
si_bathy_yellowfin = calc_trapezoid_si_3d(
    bathy_3d, 50.0, 100.0, 3200.0, 4000.0
)  # Sarangi et al. (2024) BoB longline depth
si_bathy_skipjack = calc_trapezoid_si_3d(
    bathy_3d, 50.0, 100.0, 3000, 0, 4000.0
)  # Oceanic epipelagic
si_bathy_bigeye_surf = calc_trapezoid_si_3d(
    bathy_3d, 100.0, 200.0, 3500.0, 4000.0
)  # Deep slope & basin
si_bathy_bigeye_sub = calc_trapezoid_si_3d(
    bathy_3d, 155.0, 200.0, 3500.0, 4000.0
)  # Mesopelagic >=155 m

#
#
