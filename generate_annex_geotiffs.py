# ============================================================================================
# STEP 1: GENERATE ANNEX A (SEASONAL DELTA-HSI: P6 - P1) & ANNEX B (SEASONAL DRIVERS) GEOTIFFS
# Run in your standard Python environment (same conda/venv as run_30yr_all_species_hsi.py)
# Outputs clean, strictly EEZ-masked (and >=155 m masked for subsurface) float32 GeoTIFFs
# ready for ArcGIS Pro 2x2 batch layout export via export_annex_2x2_arcpy.py.
# ============================================================================================
import os
import warnings
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.enums import Resampling
from rasterio.features import geometry_mask
import rioxarray
import xarray as xr

os.environ["SHAPE_RESTORE_SHX"] = "YES"
warnings.filterwarnings("ignore")

# ============================================================================================
# 0. CONFIGURATION
# ============================================================================================
MAIN_DIR = Path(r"C:\Users\ashik\Downloads\Thesis - Geofiles\main")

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
ANNEX_ROOT = OUT_ROOT / "06_Annex_Maps"

DIR_ANNEX_A = ANNEX_ROOT / "01_AnnexA_DeltaHSI_P6_minus_P1"
DIR_ANNEX_B_CLIM = ANNEX_ROOT / "02_AnnexB_Seasonal_Drivers_30YrClim"
DIR_ANNEX_B_ANOM = ANNEX_ROOT / "03_AnnexB_Driver_Anomalies_P6_minus_P1"

for d in [DIR_ANNEX_A, DIR_ANNEX_B_CLIM, DIR_ANNEX_B_ANOM]:
    d.mkdir(parents=True, exist_ok=True)

# True = use pure 4 km GlobColour satellite months (Sep 1997 - May 2026) for Surface Chl-a maps
# so 0.25-deg pre-SeaWiFS model pixels do not blur coastal 4 km gradients.
USE_SAT_ONLY_FOR_SURF_CHL = True

# Also export P6 - P1 spatial anomaly GeoTIFFs for all 7 drivers (optional extra plates)
EXPORT_DRIVER_ANOMALIES = True

SPECIES_LIST = [
    ("01_Kawakawa_Neritic", "Kawakawa", "surface"),
    ("02_Longtail_Tuna_Neritic", "Longtail", "surface"),
    ("03_Frigate_Tuna_Neritic", "Frigate", "surface"),
    ("04_Bullet_Tuna_Neritic", "Bullet", "surface"),
    ("05_Yellowfin_Tuna_Epipelagic", "Yellowfin", "surface"),
    ("06_Skipjack_Tuna_Epipelagic", "Skipjack", "surface"),
    ("07a_Bigeye_Tuna_Surface_Skin", "Bigeye_Surface", "surface"),
    ("07b_Bigeye_Tuna_Subsurface_155_200m", "Bigeye_Subsurface", "subsurface"),
]

SEASONS = [
    ("1_Monsoon_JJA", [6, 7, 8]),
    ("2_PostMonsoon_SON", [9, 10, 11]),
    ("3_Winter_DJF", [12, 1, 2]),
    ("4_PreMonsoon_MAM", [3, 4, 5]),
]


def save_float_geotiff(arr_2d, template_da, out_path):
    """Writes a 2D float32 GeoTIFF with nodata=-9999.0 without clipping valid negative/large values."""
    clean_arr = np.where(np.isfinite(arr_2d), arr_2d, -9999.0).astype(np.float32)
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
        compress="lzw",
    ) as dst:
        dst.write(clean_arr, 1)


def summarize_array(category, name, season, arr_2d):
    vals = arr_2d[np.isfinite(arr_2d)]
    if vals.size == 0:
        return {
            "Category": category,
            "Layer": name,
            "Season": season,
            "Valid_Px": 0,
            "Min": np.nan,
            "P02": np.nan,
            "Mean": np.nan,
            "P98": np.nan,
            "Max": np.nan,
        }
    return {
        "Category": category,
        "Layer": name,
        "Season": season,
        "Valid_Px": int(vals.size),
        "Min": round(float(np.min(vals)), 4),
        "P02": round(float(np.percentile(vals, 2)), 4),
        "Mean": round(float(np.mean(vals)), 4),
        "P98": round(float(np.percentile(vals, 98)), 4),
        "Max": round(float(np.max(vals)), 4),
    }


# ============================================================================================
# 1. BUILD MASTER 4 KM TEMPLATE, STRICT EEZ POLYGON MASK & SUBSURFACE >=155 M MASK
# ============================================================================================
print("=" * 95)
print("STAGE 1: LOADING MASTER 4 KM GRID, EEZ POLYGON MASK & GEBCO BATHYMETRY")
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
master_template = chl_sat_clipped.isel(time=0, drop=True)
H, W = master_template.shape

# Strict boolean mask: True strictly inside Bangladesh EEZ polygon
eez_poly_mask = geometry_mask(
    eez_gdf.geometry,
    out_shape=(H, W),
    transform=master_template.rio.transform(),
    invert=True,
)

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

surf_mask = eez_poly_mask & np.isfinite(bathy_vals)
sub_mask = eez_poly_mask & np.isfinite(bathy_vals) & (bathy_vals >= 155.0)
print(f"Master grid: {H} x {W} | Surface EEZ px: {surf_mask.sum()} | Subsurface (>=155 m) px: {sub_mask.sum()}")

stats_rows = []

# ============================================================================================
# 2. ANNEX A: SEASONAL DELTA-HSI (P6 - P1) GEOTIFFS (8 STRATA x 4 SEASONS = 32 TIFS)
# ============================================================================================
print("\n" + "=" * 95)
print("STAGE 2: GENERATING ANNEX A GEOTIFFS (SEASONAL DELTA-HSI = P6 - P1)")
print("=" * 95)

for sp_folder, sp_code, stratum in SPECIES_LIST:
    pentad_dir = OUT_ROOT / sp_folder / "02A_SemiDecadal_Pentads_By_Season"
    active_mask = sub_mask if stratum == "subsurface" else surf_mask

    for s_label, _ in SEASONS:
        p1_path = pentad_dir / f"{sp_code}_Geom_P1_1996Jun_2001May_{s_label}.tif"
        p6_path = pentad_dir / f"{sp_code}_Geom_P6_2021Jun_2026May_{s_label}.tif"

        if not p1_path.exists() or not p6_path.exists():
            raise FileNotFoundError(f"Missing P1/P6 GeoTIFF for {sp_code} {s_label}:\n  {p1_path}\n  {p6_path}")

        with rasterio.open(p1_path) as src1, rasterio.open(p6_path) as src6:
            a1 = src1.read(1).astype(np.float32)
            a6 = src6.read(1).astype(np.float32)
            nd1 = src1.nodata if src1.nodata is not None else -9999.0
            nd6 = src6.nodata if src6.nodata is not None else -9999.0

        a1 = np.where((a1 == nd1) | (a1 < 0.0) | (a1 > 1.5), np.nan, a1)
        a6 = np.where((a6 == nd6) | (a6 < 0.0) | (a6 > 1.5), np.nan, a6)

        delta_hsi = np.where(active_mask, a6 - a1, np.nan).astype(np.float32)
        out_tif = DIR_ANNEX_A / f"{sp_code}_DeltaHSI_P6_minus_P1_{s_label}.tif"
        save_float_geotiff(delta_hsi, master_template, out_tif)
        stats_rows.append(summarize_array("AnnexA_DeltaHSI", sp_code, s_label, delta_hsi))

    print(f"  [OK] {sp_code:18s} -> 4 seasonal Delta-HSI GeoTIFFs saved")

# ============================================================================================
# 3. ANNEX B: SEASONAL OCEANOGRAPHIC DRIVER MAPS (7 DRIVERS x 4 SEASONS = 28 TIFS)
# ============================================================================================
print("\n" + "=" * 95)
print("STAGE 3: ALIGNING 360 MONTHS & GENERATING ANNEX B SEASONAL DRIVER GEOTIFFS")
print("=" * 95)

ds_phy_surf = xr.open_dataset(PHY_SURF_PATH)
ds_phy_sub = xr.open_dataset(PHY_SUB_PATH)
ds_chl_mod = xr.open_dataset(CHL_MOD_SURF_PATH)
ds_chl_sub = xr.open_dataset(CHL_SUB_PATH)

dates_pd = pd.to_datetime(ds_phy_surf["time"].values)
month_strs = dates_pd.strftime("%Y-%m").values
cal_years_arr = dates_pd.year.values
cal_months_arr = dates_pd.month.values
cycle_years_arr = np.where(cal_months_arr >= 6, cal_years_arr, cal_years_arr - 1)
n_months = len(month_strs)

sst_3d = np.full((n_months, H, W), np.nan, dtype=np.float32)
sss_3d = np.full((n_months, H, W), np.nan, dtype=np.float32)
chl_surf_3d = np.full((n_months, H, W), np.nan, dtype=np.float32)
ssh_3d = np.full((n_months, H, W), np.nan, dtype=np.float32)
temp_sub_3d = np.full((n_months, H, W), np.nan, dtype=np.float32)
sal_sub_3d = np.full((n_months, H, W), np.nan, dtype=np.float32)
chl_sub_3d = np.full((n_months, H, W), np.nan, dtype=np.float32)


def reproject_slice_to_4km(da_2d):
    if "longitude" in da_2d.dims or "longitude" in da_2d.coords:
        da_2d = da_2d.rename({"longitude": "x", "latitude": "y"})
    da_2d = da_2d.rio.write_crs("EPSG:4326")
    matched = da_2d.rio.reproject_match(
        master_template, resampling=Resampling.bilinear
    ).values
    return np.where(np.abs(matched) < 1e10, matched, np.nan).astype(np.float32)


for idx, m_str in enumerate(month_strs):
    p_surf = ds_phy_surf.isel(time=idx)
    if "depth" in p_surf.dims:
        p_surf = p_surf.isel(depth=0, drop=True)

    sst_3d[idx] = np.where(surf_mask, reproject_slice_to_4km(p_surf["thetao"]), np.nan)
    sss_3d[idx] = np.where(surf_mask, reproject_slice_to_4km(p_surf["so"]), np.nan)
    ssh_3d[idx] = np.where(surf_mask, reproject_slice_to_4km(p_surf["zos"]), np.nan)

    if m_str < "1997-09":
        if not USE_SAT_ONLY_FOR_SURF_CHL:
            c_mod = ds_chl_mod.sel(time=ds_phy_surf["time"].isel(time=idx), method="nearest")
            if "depth" in c_mod.dims:
                c_mod = c_mod.isel(depth=0, drop=True)
            chl_surf_3d[idx] = np.where(surf_mask, reproject_slice_to_4km(c_mod["chl"]), np.nan)
    else:
        c_sat = chl_sat_clipped.sel(time=ds_phy_surf["time"].isel(time=idx), method="nearest").values
        c_sat = np.where(np.abs(c_sat) < 1e10, c_sat, np.nan).astype(np.float32)
        chl_surf_3d[idx] = np.where(surf_mask, c_sat, np.nan)

    p_sub = ds_phy_sub.isel(time=idx).mean(dim="depth", skipna=True)
    temp_sub_3d[idx] = np.where(sub_mask, reproject_slice_to_4km(p_sub["thetao"]), np.nan)
    sal_sub_3d[idx] = np.where(sub_mask, reproject_slice_to_4km(p_sub["so"]), np.nan)

    c_sub = ds_chl_sub.isel(time=idx).mean(dim="depth", skipna=True)
    chl_sub_3d[idx] = np.where(sub_mask, reproject_slice_to_4km(c_sub["chl"]), np.nan)

    if (idx + 1) % 60 == 0 or idx == n_months - 1:
        print(f"  Aligned {idx + 1}/{n_months} months (through {m_str})")

DRIVERS = [
    ("01_SST_Surface_C", sst_3d, surf_mask),
    ("02_SSS_Surface_PSU", sss_3d, surf_mask),
    ("03_Chla_Surface_mgm3", chl_surf_3d, surf_mask),
    ("04_SSH_Surface_m", ssh_3d, surf_mask),
    ("05_Temp_Subsurface_C", temp_sub_3d, sub_mask),
    ("06_Sal_Subsurface_PSU", sal_sub_3d, sub_mask),
    ("07_Chla_Subsurface_mgm3", chl_sub_3d, sub_mask),
]

for drv_code, arr_3d, mask_2d in DRIVERS:
    for s_label, m_list in SEASONS:
        s_mask = np.isin(cal_months_arr, m_list)
        clim_2d = np.where(mask_2d, np.nanmean(arr_3d[s_mask], axis=0), np.nan).astype(np.float32)
        out_clim = DIR_ANNEX_B_CLIM / f"{drv_code}_30YrClim_{s_label}.tif"
        save_float_geotiff(clim_2d, master_template, out_clim)
        stats_rows.append(summarize_array("AnnexB_30YrClim", drv_code, s_label, clim_2d))

        if EXPORT_DRIVER_ANOMALIES:
            p1_mask = s_mask & (cycle_years_arr >= 1996) & (cycle_years_arr <= 2000)
            p6_mask = s_mask & (cycle_years_arr >= 2021) & (cycle_years_arr <= 2025)
            p1_2d = np.nanmean(arr_3d[p1_mask], axis=0)
            p6_2d = np.nanmean(arr_3d[p6_mask], axis=0)
            anom_2d = np.where(mask_2d, p6_2d - p1_2d, np.nan).astype(np.float32)
            out_anom = DIR_ANNEX_B_ANOM / f"{drv_code}_Delta_P6_minus_P1_{s_label}.tif"
            save_float_geotiff(anom_2d, master_template, out_anom)
            stats_rows.append(summarize_array("AnnexB_Delta_P6_P1", drv_code, s_label, anom_2d))

    print(f"  [OK] {drv_code:24s} -> 4 seasonal 30-Yr Clim (+ P6-P1 Anomaly) GeoTIFFs saved")

df_stats = pd.DataFrame(stats_rows)
stats_csv = ANNEX_ROOT / "Annex_Raster_Stats_Summary.csv"
df_stats.to_csv(stats_csv, index=False)

print("\n" + "=" * 95)
print("COMBINED 4-SEASON RANGE SUMMARY (USE TO VERIFY ARCPY COLORBAR BOUNDS):")
print("=" * 95)
grp = (
    df_stats.groupby(["Category", "Layer"], sort=False)
    .agg(Global_Min=("Min", "min"), P02_Min=("P02", "min"), P98_Max=("P98", "max"), Global_Max=("Max", "max"))
    .reset_index()
)
print(grp.to_string(index=False))
print(f"\nSaved raster statistics to: {stats_csv}")
print("STEP 1 COMPLETE. Now run export_annex_2x2_arcpy.py inside ArcGIS Pro.")
