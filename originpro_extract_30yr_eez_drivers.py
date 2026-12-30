# ============================================================================================
# EEZ-MASKED 30-YEAR (JUNE 1996 – MAY 2026) OCEANOGRAPHIC DRIVER EXTRACTOR FOR ORIGINPRO
# Exact 4 km Master Grid & Mask Parity with run_30yr_all_species_hsi.py
# Exports:
#   1. Annual_30Yr_Oceanographic_Drivers_EEZ_1996_2026.csv  (UTF-8-SIG, 30 June–May cycles)
#   2. OriginPro_Oceanographic_Drivers_EEZ_30Yr.xlsx        (Annual, 4 Seasons, 12-Mo Clim,
#                                                            Pentads P1–P6, & 360-Month Raw)
# ============================================================================================
import os
import warnings
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rioxarray
import xarray as xr
from rasterio.enums import Resampling

os.environ["SHAPE_RESTORE_SHX"] = "YES"
warnings.filterwarnings("ignore")

# ============================================================================================
# 1. FILE PATHS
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

OUT_DIR = MAIN_DIR / "05_Outputs_1996Jun_2026May"
OUT_DIR.mkdir(parents=True, exist_ok=True)

OUT_ANNUAL_CSV = OUT_DIR / "Annual_30Yr_Oceanographic_Drivers_EEZ_1996_2026.csv"
OUT_EXCEL = OUT_DIR / "OriginPro_Oceanographic_Drivers_EEZ_30Yr.xlsx"

# ============================================================================================
# 2. LOAD EEZ BOUNDARY, MASTER 4 KM TEMPLATE & BATHYMETRY MASK
# ============================================================================================
print("=" * 95)
print("STAGE 1: BUILDING 4 KM BANGLADESH EEZ MASK & ALIGNING 360 MONTHLY NETCDF SLICES")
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

# Master 4 km 2D template (identical to run_30yr_all_species_hsi.py)
master_template = chl_sat_clipped.isel(time=0, drop=True)
H, W = master_template.shape

# Explicit boolean EEZ polygon mask on the 4 km grid (prevents bounding-box leakage
# in pre-SeaWiFS 0.25 deg Chl-a and 155–200 m subsurface grids)
ones_grid = (
    xr.ones_like(master_template, dtype=np.float32)
    .rio.write_crs("EPSG:4326")
    .rio.write_nodata(np.nan)
)
eez_poly_mask = ~np.isnan(
    ones_grid.rio.clip(eez_gdf.geometry, eez_gdf.crs, drop=False).values
)

# Align static GEBCO bathymetry (positive depth in meters)
bathy_raw = rioxarray.open_rasterio(BATHY_PATH, masked=True).squeeze(drop=True)
if bathy_raw.rio.crs is None:
    bathy_raw = bathy_raw.rio.write_crs("EPSG:4326")
bathy_grid = bathy_raw.rio.reproject_match(
    master_template, resampling=Resampling.bilinear
)
bathy_vals = np.where(
    eez_poly_mask & (bathy_grid.values >= 0.0) & (bathy_grid.values <= 6000.0),
    bathy_grid.values,
    np.nan,
).astype(np.float32)

print(
    f"Master 4 km grid: {H} x {W} | EEZ polygon pixels: {int(np.sum(eez_poly_mask))} | "
    f"Valid ocean pixels: {int(np.sum(~np.isnan(bathy_vals)))} | "
    f"Depth >= 155 m pixels: {int(np.sum(bathy_vals >= 155.0))}"
)

# ============================================================================================
# 3. ALIGN ALL 360 MONTHS (1996-06 TO 2026-05) INTO 3D ARRAYS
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

if n_months != 360:
    print(f"[WARNING] Expected 360 monthly slices, found {n_months}.")

# Study Year Cycle: June Y to May Y+1 -> Study_Year_Start = Y (1996..2025)
study_start_arr = np.where(cal_months_arr >= 6, cal_years_arr, cal_years_arr - 1)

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
    """Bilinearly aligns a 2D lat/lon slice to the 4 km master grid and masks to EEZ."""
    if "longitude" in da_2d.dims or "longitude" in da_2d.coords:
        da_2d = da_2d.rename({"longitude": "x", "latitude": "y"})
    da_2d = da_2d.rio.write_crs("EPSG:4326")
    matched = da_2d.rio.reproject_match(
        master_template, resampling=Resampling.bilinear
    ).values
    return np.where(eez_poly_mask & (np.abs(matched) < 1e10), matched, np.nan).astype(
        np.float32
    )


for idx, m_str in enumerate(month_strs):
    t_target = ds_phy_surf["time"].isel(time=idx)

    # 1. Surface Physics (0.5 m)
    p_surf = ds_phy_surf.isel(time=idx)
    if "depth" in p_surf.dims:
        p_surf = p_surf.isel(depth=0, drop=True)

    sst_slice = reproject_slice_to_4km(p_surf["thetao"])
    if np.nanmean(sst_slice) > 100.0:
        sst_slice = sst_slice - 273.15
    sst_surf_3d[idx] = sst_slice
    sss_surf_3d[idx] = reproject_slice_to_4km(p_surf["so"])
    ssh_surf_3d[idx] = reproject_slice_to_4km(p_surf["zos"])
    mld_surf_3d[idx] = reproject_slice_to_4km(p_surf["mlotst"])

    u_val = reproject_slice_to_4km(p_surf["uo"])
    v_val = reproject_slice_to_4km(p_surf["vo"])
    vel_surf_3d[idx] = np.sqrt(u_val**2 + v_val**2)

    # 2. Surface Chl-a (1996-06..1997-08 Model; 1997-09..2026-05 4 km GlobColour)
    if m_str < "1997-09":
        c_mod = ds_chl_mod.sel(time=t_target, method="nearest")
        if "depth" in c_mod.dims:
            c_mod = c_mod.isel(depth=0, drop=True)
        chl_surf_3d[idx] = reproject_slice_to_4km(c_mod["chl"])
    else:
        c_sat = chl_sat_clipped.sel(time=t_target, method="nearest")
        c_vals = c_sat.values
        chl_surf_3d[idx] = np.where(
            eez_poly_mask & (np.abs(c_vals) < 1e10), c_vals, np.nan
        ).astype(np.float32)

    # 3. Subsurface (155–200 m depth mean) Physics & Chl-a
    p_sub = ds_phy_sub.isel(time=idx).mean(dim="depth", skipna=True)
    sub_t_slice = reproject_slice_to_4km(p_sub["thetao"])
    if np.nanmean(sub_t_slice) > 100.0:
        sub_t_slice = sub_t_slice - 273.15
    temp_sub_3d[idx] = sub_t_slice
    sal_sub_3d[idx] = reproject_slice_to_4km(p_sub["so"])

    c_sub = ds_chl_sub.isel(time=idx).mean(dim="depth", skipna=True)
    chl_sub_3d[idx] = reproject_slice_to_4km(c_sub["chl"])

    if (idx + 1) % 60 == 0 or idx == n_months - 1:
        print(f"    Aligned {idx + 1:3d}/{n_months} months (through {m_str})")

# Close NetCDF handles
for ds in (ds_phy_surf, ds_phy_sub, ds_chl_mod, ds_chl_sat, ds_chl_sub):
    ds.close()

# Pixel-wise 30-year SSHA (m), identical to run_30yr_all_species_hsi.py
ssh_30yr_mean = np.nanmean(ssh_surf_3d, axis=0, keepdims=True)
ssha_surf_3d = ssh_surf_3d - ssh_30yr_mean

# ============================================================================================
# 4. EXTRACT MONTHLY EEZ SPATIAL MEANS (EXACT SURFACE & SUBSURFACE STRATA MASKS)
# ============================================================================================
print("\n" + "=" * 95)
print("STAGE 2: EXTRACTING EEZ-MASKED MONTHLY, SEASONAL, ANNUAL & PENTAD SUMMARIES")
print("=" * 95)

EN_DASH = "\u2013"

month_names = [
    "Jan",
    "Feb",
    "Mar",
    "Apr",
    "May",
    "Jun",
    "Jul",
    "Aug",
    "Sep",
    "Oct",
    "Nov",
    "Dec",
]
month_map = {i + 1: m for i, m in enumerate(month_names)}

SEASON_MAP = {
    6: "JJA",
    7: "JJA",
    8: "JJA",
    9: "SON",
    10: "SON",
    11: "SON",
    12: "DJF",
    1: "DJF",
    2: "DJF",
    3: "MAM",
    4: "MAM",
    5: "MAM",
}

PENTAD_ORDER = [
    f"P1 (1996{EN_DASH}2001)",
    f"P2 (2001{EN_DASH}2006)",
    f"P3 (2006{EN_DASH}2011)",
    f"P4 (2011{EN_DASH}2016)",
    f"P5 (2016{EN_DASH}2021)",
    f"P6 (2021{EN_DASH}2026)",
]


def assign_pentad(start_yr):
    if 1996 <= start_yr <= 2000:
        return PENTAD_ORDER[0]
    if 2001 <= start_yr <= 2005:
        return PENTAD_ORDER[1]
    if 2006 <= start_yr <= 2010:
        return PENTAD_ORDER[2]
    if 2011 <= start_yr <= 2015:
        return PENTAD_ORDER[3]
    if 2016 <= start_yr <= 2020:
        return PENTAD_ORDER[4]
    if 2021 <= start_yr <= 2025:
        return PENTAD_ORDER[5]
    return "Other"


def format_season_period(start_yr, season_code):
    """Exact calendar-aligned label for each 3-month season within a June–May study cycle."""
    if season_code == "JJA":
        return f"Jun{EN_DASH}Aug {start_yr}"
    if season_code == "SON":
        return f"Sep{EN_DASH}Nov {start_yr}"
    if season_code == "DJF":
        return f"Dec {start_yr}{EN_DASH}Feb {start_yr + 1}"
    if season_code == "MAM":
        return f"Mar{EN_DASH}May {start_yr + 1}"
    return ""


monthly_rows = []
for idx, m_str in enumerate(month_strs):
    cm = int(cal_months_arr[idx])
    sy = int(study_start_arr[idx])
    is_sat_chl = m_str >= "1997-09"

    # Surface mask matches run_30yr_all_species_hsi.py + explicit EEZ polygon mask
    surf_mask = (
        eez_poly_mask
        & ~np.isnan(bathy_vals)
        & ~np.isnan(sst_surf_3d[idx])
        & ~np.isnan(chl_surf_3d[idx])
    )
    # Subsurface (155–200 m) mask matches Bigeye_Subsurface in run_30yr_all_species_hsi.py
    sub_mask = (
        eez_poly_mask
        & ~np.isnan(bathy_vals)
        & (bathy_vals >= 155.0)
        & ~np.isnan(temp_sub_3d[idx])
        & ~np.isnan(chl_sub_3d[idx])
    )

    chl_surf_mean = float(np.nanmean(chl_surf_3d[idx][surf_mask]))

    monthly_rows.append(
        {
            "YearMonth": m_str,
            "Cal_Year": int(cal_years_arr[idx]),
            "Cal_Month": cm,
            "Month": month_map[cm],
            "Study_Year_Start": sy,
            "Study_Year": f"{sy}{EN_DASH}{str(sy + 1)[-2:]}",
            "Study_Cycle_Full": f"Jun {sy}{EN_DASH}May {sy + 1}",
            "Season": SEASON_MAP[cm],
            "Pentad": assign_pentad(sy),
            "Chl_Source": "GlobColour_4km" if is_sat_chl else "CMEMS_Model_0.25deg",
            "Surf_Valid_Px": int(np.sum(surf_mask)),
            "Sub_Valid_Px": int(np.sum(sub_mask)),
            # Core Surface Drivers (0.5 m)
            "SST_Surface_C": float(np.nanmean(sst_surf_3d[idx][surf_mask])),
            "SSS_Surface_PSU": float(np.nanmean(sss_surf_3d[idx][surf_mask])),
            "Chla_Surface_mg_m3": chl_surf_mean,
            "Chla_Surface_SatOnly_mg_m3": chl_surf_mean if is_sat_chl else np.nan,
            "SSH_Surface_m": float(np.nanmean(ssh_surf_3d[idx][surf_mask])),
            # Core Subsurface Drivers (155–200 m)
            "Temp_Subsurface_C": float(np.nanmean(temp_sub_3d[idx][sub_mask])),
            "Sal_Subsurface_PSU": float(np.nanmean(sal_sub_3d[idx][sub_mask])),
            "Chla_Subsurface_mg_m3": float(np.nanmean(chl_sub_3d[idx][sub_mask])),
            # Auxiliary Surface Physics Drivers
            "SSHA_Surface_m": float(np.nanmean(ssha_surf_3d[idx][surf_mask])),
            "MLD_Surface_m": float(np.nanmean(mld_surf_3d[idx][surf_mask])),
            "Vel_Surface_m_s": float(np.nanmean(vel_surf_3d[idx][surf_mask])),
        }
    )

df_monthly = pd.DataFrame(monthly_rows)

# Sanity print on pixel footprint across the pre-SeaWiFS / SeaWiFS boundary
px_pre = df_monthly[df_monthly["YearMonth"] == "1996-06"].iloc[0]
px_sat = df_monthly[df_monthly["YearMonth"] == "1997-09"].iloc[0]
print(
    f"Footprint check -> 1996-06 (Model Chl):  Surf={px_pre['Surf_Valid_Px']} px, "
    f"Sub={px_pre['Sub_Valid_Px']} px"
)
print(
    f"Footprint check -> 1997-09 (Sat4km Chl): Surf={px_sat['Surf_Valid_Px']} px, "
    f"Sub={px_sat['Sub_Valid_Px']} px"
)

DRIVER_COLS = [
    "SST_Surface_C",
    "SSS_Surface_PSU",
    "Chla_Surface_mg_m3",
    "Chla_Surface_SatOnly_mg_m3",
    "SSH_Surface_m",
    "Temp_Subsurface_C",
    "Sal_Subsurface_PSU",
    "Chla_Subsurface_mg_m3",
    "SSHA_Surface_m",
    "MLD_Surface_m",
    "Vel_Surface_m_s",
]


# ============================================================================================
# 5. AGGREGATE INTO 30 COMPLETE STUDY YEARS (JUN 1996–MAY 2026) & 4 SEASONS
# ============================================================================================
def aggregate_study_years(df_in, required_months_for_sat_chl, season_code=None):
    """Aggregates monthly EEZ means to 30 June–May Study Cycles (4-decimal precision)."""
    grp = df_in.groupby(
        ["Study_Year_Start", "Study_Year", "Study_Cycle_Full", "Pentad"],
        as_index=False,
    )
    out = grp[DRIVER_COLS].mean()

    # Enforce strict completeness for SatOnly Chl-a (no partial years in trend tests)
    sat_counts = (
        df_in.groupby("Study_Year_Start")["Chla_Surface_SatOnly_mg_m3"]
        .count()
        .reindex(out["Study_Year_Start"])
        .values
    )
    out.loc[sat_counts < required_months_for_sat_chl, "Chla_Surface_SatOnly_mg_m3"] = (
        np.nan
    )

    out = out.sort_values("Study_Year_Start").reset_index(drop=True)

    # For seasonal sheets, insert exact calendar-aligned season span (e.g., Mar–May 2026)
    if season_code is not None:
        out.insert(
            3,
            "Season_Period",
            [
                format_season_period(int(y), season_code)
                for y in out["Study_Year_Start"]
            ],
        )

    out[DRIVER_COLS] = out[DRIVER_COLS].round(4)
    return out


# 5A. Annual 30-Year Table (12 months/cycle; SatOnly complete for 1998–99 to 2025–26, n=28)
df_annual_30yr = aggregate_study_years(df_monthly, required_months_for_sat_chl=12)

# 5B. Seasonal 30-Year Tables (3 months/season/cycle)
seasonal_dfs = {}
for s_code in ["JJA", "SON", "DJF", "MAM"]:
    df_s = df_monthly[df_monthly["Season"] == s_code]
    seasonal_dfs[s_code] = aggregate_study_years(
        df_s, required_months_for_sat_chl=3, season_code=s_code
    )

# 5C. EEZ-Masked 12-Month Climatology (30-Yr Baseline, P1, and P6)
clim_12m = pd.DataFrame({"Month": month_names})
for col in DRIVER_COLS:
    g_all = df_monthly.groupby("Month")[col]
    g_p1 = df_monthly[df_monthly["Pentad"] == PENTAD_ORDER[0]].groupby("Month")[col]
    g_p6 = df_monthly[df_monthly["Pentad"] == PENTAD_ORDER[-1]].groupby("Month")[col]

    clim_12m[f"{col}_30Yr_Mean"] = g_all.mean().reindex(month_names).round(4).values
    clim_12m[f"{col}_30Yr_SD"] = g_all.std().reindex(month_names).round(4).values
    clim_12m[f"{col}_P1_Mean"] = g_p1.mean().reindex(month_names).round(4).values
    clim_12m[f"{col}_P1_SD"] = g_p1.std().reindex(month_names).round(4).values
    clim_12m[f"{col}_P6_Mean"] = g_p6.mean().reindex(month_names).round(4).values
    clim_12m[f"{col}_P6_SD"] = g_p6.std().reindex(month_names).round(4).values

# 5D. Pentad Summary Table (Annual + Seasonal P1..P6 with Inter-Annual SD & Delta P6-P1)
pentad_rows = []
for scope_label, df_scope in [("Annual", df_annual_30yr)] + [
    (s, seasonal_dfs[s]) for s in ["JJA", "SON", "DJF", "MAM"]
]:
    for col in DRIVER_COLS:
        p_grp = df_scope.groupby("Pentad")[col]
        p_means = p_grp.mean().reindex(PENTAD_ORDER)
        p_sds = p_grp.std().reindex(PENTAD_ORDER)
        row = {
            "Scope": scope_label,
            "Driver": col,
            "Baseline_30Yr_Mean": round(float(df_scope[col].mean()), 4),
            "Baseline_30Yr_InterAnnual_SD": round(float(df_scope[col].std()), 4),
        }
        for i, p_name in enumerate(PENTAD_ORDER, start=1):
            row[f"P{i}_Mean"] = (
                round(float(p_means[p_name]), 4)
                if pd.notna(p_means[p_name])
                else np.nan
            )
            row[f"P{i}_SD"] = (
                round(float(p_sds[p_name]), 4) if pd.notna(p_sds[p_name]) else np.nan
            )
        row["Delta_P6_minus_P1"] = (
            round(float(p_means[PENTAD_ORDER[-1]] - p_means[PENTAD_ORDER[0]]), 4)
            if pd.notna(p_means[PENTAD_ORDER[-1]])
            and pd.notna(p_means[PENTAD_ORDER[0]])
            else np.nan
        )
        pentad_rows.append(row)

df_pentads = pd.DataFrame(pentad_rows)

# ============================================================================================
# 6. EXPORT CSV (UTF-8-SIG FOR CLEAN EN-DASH IN WINDOWS/ORIGINPRO) & EXCEL WORKBOOK
# ============================================================================================
df_annual_30yr.to_csv(OUT_ANNUAL_CSV, index=False, encoding="utf-8-sig")

with pd.ExcelWriter(OUT_EXCEL, engine="openpyxl") as writer:
    df_annual_30yr.to_excel(writer, sheet_name="Annual_30Yr", index=False)
    for s_code in ["JJA", "SON", "DJF", "MAM"]:
        seasonal_dfs[s_code].to_excel(
            writer, sheet_name=f"Seasonal_{s_code}_30Yr", index=False
        )
    clim_12m.to_excel(writer, sheet_name="Climatology_12Month_EEZ", index=False)
    df_pentads.to_excel(writer, sheet_name="Pentads_P1_to_P6_Check", index=False)
    df_monthly_out = df_monthly.copy()
    df_monthly_out[DRIVER_COLS] = df_monthly_out[DRIVER_COLS].round(4)
    df_monthly_out.to_excel(writer, sheet_name="Monthly_360_EEZ", index=False)

print("\n" + "=" * 95)
print("30-YEAR ANNUAL EEZ DRIVER PREVIEW (CORE 7 PARAMETERS + SAT-ONLY CHL-A):")
print("=" * 95)
preview_cols = [
    "Study_Cycle_Full",
    "SST_Surface_C",
    "SSS_Surface_PSU",
    "Chla_Surface_mg_m3",
    "Chla_Surface_SatOnly_mg_m3",
    "SSH_Surface_m",
    "Temp_Subsurface_C",
    "Sal_Subsurface_PSU",
    "Chla_Subsurface_mg_m3",
]
print(df_annual_30yr[preview_cols].to_string(index=False))
print(f"\n[SAVED] 30-row CSV:        {OUT_ANNUAL_CSV}")
print(f"[SAVED] OriginPro Excel:   {OUT_EXCEL}")
