import os

import numpy as np
import pandas as pd
import xarray as xr

base_main = r"C:\Users\ashik\Downloads\Thesis - Geofiles\main"
out_dir = os.path.join(base_main, "05_Outputs_1996Jun_2026May")
out_excel = os.path.join(out_dir, "OriginPro_Oceanographic_Drivers.xlsx")

# Exact CMEMS NetCDF file paths
f_phy_surf = os.path.join(
    base_main, r"03_Copernicus_Phy\CMEMS_Phy_Surface_1996Jun_2026May.nc"
)
f_phy_sub = os.path.join(
    base_main, r"03_Copernicus_Phy\CMEMS_Phy_Subsurface_155_200m_1996Jun_2026May.nc"
)
f_chl_mod = os.path.join(
    base_main, r"04_GlobColour_Chl\CMEMS_Chl_ModelSurface_1996Jun_1997Aug.nc"
)
f_chl_sat = os.path.join(
    base_main, r"04_GlobColour_Chl\CMEMS_Chl_Sat4km_1997Sep_2026May.nc"
)
f_chl_sub = os.path.join(
    base_main, r"04_GlobColour_Chl\CMEMS_Chl_Subsurface_155_200m_1996Jun_2026May.nc"
)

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


def extract_spatial_mean(nc_path, var_candidates):
    ds = xr.open_dataset(nc_path)
    matched_var = None
    for v in ds.data_vars:
        if any(c == v.lower() or c in v.lower() for c in var_candidates):
            matched_var = v
            break
    if not matched_var:
        ds.close()
        raise ValueError(
            f"Could not find {var_candidates} in {os.path.basename(nc_path)}. Vars: {list(ds.data_vars)}"
        )

    da = ds[matched_var]
    # Average over all non-time dimensions (depth, latitude, longitude)
    time_dim = [d for d in da.dims if "time" in d.lower() or d.lower() == "t"][0]
    spatial_dims = [d for d in da.dims if d != time_dim]
    s = da.mean(dim=spatial_dims, skipna=True).to_series()
    ds.close()

    # Convert index to monthly PeriodIndex (YYYY-MM)
    s.index = pd.to_datetime(s.index).to_period("M")
    s = s.groupby(level=0).mean()
    return s


print("Extracting pure Surface (0.5m) and Subsurface (155-200m) driver series...")

# 1. Surface Physical Drivers (~0.5m)
s_sst_surf = extract_spatial_mean(f_phy_surf, ["thetao", "sst", "temp"])
if s_sst_surf.mean() > 100:
    s_sst_surf -= 273.15
s_sss_surf = extract_spatial_mean(f_phy_surf, ["so", "sss", "sal"])
s_ssh_surf = extract_spatial_mean(f_phy_surf, ["zos", "adt", "ssh", "sla"])

# 2. Surface Chlorophyll-a (~0.5m: stitch 15-month Model + 345-month Sat4km)
s_chl_1 = extract_spatial_mean(f_chl_mod, ["chl", "chlor_a"])
s_chl_2 = extract_spatial_mean(f_chl_sat, ["chl", "chlor_a"])
s_chl_surf = pd.concat([s_chl_1, s_chl_2]).sort_index()
s_chl_surf = s_chl_surf[~s_chl_surf.index.duplicated(keep="last")]

# 3. Subsurface Drivers (155-200m depth mean)
s_temp_sub = extract_spatial_mean(f_phy_sub, ["thetao", "temp"])
if s_temp_sub.mean() > 100:
    s_temp_sub -= 273.15
s_sss_sub = extract_spatial_mean(f_phy_sub, ["so", "sss", "sal"])
s_chl_sub = extract_spatial_mean(f_chl_sub, ["chl", "chlor_a"])

combined_df = pd.DataFrame(
    {
        "SST_Surface": s_sst_surf,
        "SSS_Surface": s_sss_surf,
        "Chla_Surface": s_chl_surf,
        "SSH_Surface": s_ssh_surf,
        "Temp_Subsurface": s_temp_sub,
        "SSS_Subsurface": s_sss_sub,
        "Chla_Subsurface": s_chl_sub,
    }
).sort_index()

combined_df = combined_df[
    (combined_df.index >= "1996-06") & (combined_df.index <= "2026-05")
]
driver_cols = list(combined_df.columns)

for col in driver_cols:
    print(
        f"  [OK] {col:16s} | 30-Yr Mean: {combined_df[col].mean():.3f} | Min: {combined_df[col].min():.3f} | Max: {combined_df[col].max():.3f}"
    )

combined_df["YearMonth"] = combined_df.index.astype(str)
combined_df["Month_Num"] = combined_df.index.month
combined_df["Month"] = combined_df["Month_Num"].map(month_map)


def assign_pentad(ym_period):
    dt = ym_period.to_timestamp()
    adj_year = dt.year if dt.month >= 6 else dt.year - 1
    if 1996 <= adj_year <= 2000:
        return "P1 (1996–2001)"
    if 2001 <= adj_year <= 2005:
        return "P2 (2001–2006)"
    if 2006 <= adj_year <= 2010:
        return "P3 (2006–2011)"
    if 2011 <= adj_year <= 2015:
        return "P4 (2011–2016)"
    if 2016 <= adj_year <= 2020:
        return "P5 (2016–2021)"
    if 2021 <= adj_year <= 2025:
        return "P6 (2021–2026)"
    return "Other"


combined_df["Pentad"] = [assign_pentad(idx) for idx in combined_df.index]

with pd.ExcelWriter(out_excel, engine="openpyxl") as writer:
    summary_12m = pd.DataFrame({"Month": month_names})

    for d_col in driver_cols:
        g_all = combined_df.groupby("Month")[d_col]
        g_p1 = combined_df[combined_df["Pentad"] == "P1 (1996–2001)"].groupby("Month")[
            d_col
        ]
        g_p6 = combined_df[combined_df["Pentad"] == "P6 (2021–2026)"].groupby("Month")[
            d_col
        ]

        df_d = pd.DataFrame(
            {
                "Month": month_names,
                "30-Year Baseline (1996–2026)": g_all.mean()
                .reindex(month_names)
                .round(4)
                .values,
                "30Yr_SD": g_all.std().reindex(month_names).round(4).values,
                "P1 Baseline (1996–2001)": g_p1.mean()
                .reindex(month_names)
                .round(4)
                .values,
                "P1_SD": g_p1.std().reindex(month_names).round(4).values,
                "P6 Recent (2021–2026)": g_p6.mean()
                .reindex(month_names)
                .round(4)
                .values,
                "P6_SD": g_p6.std().reindex(month_names).round(4).values,
            }
        )
        df_d.to_excel(writer, sheet_name=d_col[:31], index=False)

        summary_12m[f"{d_col}_30Yr_Mean"] = df_d["30-Year Baseline (1996–2026)"]
        summary_12m[f"{d_col}_30Yr_SD"] = df_d["30Yr_SD"]
        summary_12m[f"{d_col}_P6_Mean"] = df_d["P6 Recent (2021–2026)"]
        summary_12m[f"{d_col}_P6_SD"] = df_d["P6_SD"]

    summary_12m.to_excel(writer, sheet_name="All_Drivers_12Month", index=False)
    cols_order = ["YearMonth", "Month", "Pentad"] + driver_cols
    combined_df[cols_order].round(4).to_excel(
        writer, sheet_name="All_Drivers_360Months", index=False
    )

print(f"\nSUCCESS! Clean Surface & Subsurface workbook saved to:\n{out_excel}")
