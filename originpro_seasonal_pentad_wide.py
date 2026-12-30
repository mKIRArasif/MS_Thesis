import glob
import os

import pandas as pd

base_dir = r"C:\Users\ashik\Downloads\Thesis - Geofiles\main\05_Outputs_1996Jun_2026May"
out_excel = os.path.join(base_dir, "OriginPro_2Panel_Seasonal_Pentads.xlsx")

pentad_map = {
    "P1_1996Jun_2001May": "P1 (1996–2001)",
    "P2_2001Jun_2006May": "P2 (2001–2006)",
    "P3_2006Jun_2011May": "P3 (2006–2011)",
    "P4_2011Jun_2016May": "P4 (2011–2016)",
    "P5_2016Jun_2021May": "P5 (2016–2021)",
    "P6_2021Jun_2026May": "P6 (2021–2026)",
}

season_map = {
    "1_Monsoon_JJA": "Monsoon (JJA)",
    "2_PostMonsoon_SON": "Post-Monsoon (SON)",
    "3_Winter_DJF": "Winter (DJF)",
    "4_PreMonsoon_MAM": "Pre-Monsoon (MAM)",
}

season_order = [
    "Monsoon (JJA)",
    "Post-Monsoon (SON)",
    "Winter (DJF)",
    "Pre-Monsoon (MAM)",
]
pentad_order = list(pentad_map.values())


def find_col(df, candidates):
    for c in candidates:
        if c in df.columns:
            return c
    return None


pattern = os.path.join(
    base_dir, "*", "04_Summary_CSVs", "*_SemiDecadal_Pentads_By_Season_Summary.csv"
)
species_csvs = sorted(glob.glob(pattern))

with pd.ExcelWriter(out_excel, engine="openpyxl") as writer:
    for csv_path in species_csvs:
        fname = os.path.basename(csv_path)
        sp_name = fname.replace("_SemiDecadal_Pentads_By_Season_Summary.csv", "")
        sub = pd.read_csv(csv_path)

        sub["Pentad_Clean"] = sub["Pentad"].map(pentad_map).fillna(sub["Pentad"])
        sub["Season_Clean"] = sub["Season"].map(season_map).fillna(sub["Season"])

        col_g_mean = find_col(sub, ["HSI_Geom_Mean", "Geom_Mean"])
        col_g_sd = find_col(sub, ["HSI_Geom_SD", "Geom_SD"])
        col_g_pfz = find_col(sub, ["High_Suit_Geom_Pct (>0.7)", "Geom_PFZ_Pct (>0.7)"])

        p_mean = sub.pivot(
            index="Pentad_Clean", columns="Season_Clean", values=col_g_mean
        ).reindex(index=pentad_order, columns=season_order)
        p_sd = sub.pivot(
            index="Pentad_Clean", columns="Season_Clean", values=col_g_sd
        ).reindex(index=pentad_order, columns=season_order)
        p_pfz = sub.pivot(
            index="Pentad_Clean", columns="Season_Clean", values=col_g_pfz
        ).reindex(index=pentad_order, columns=season_order)

        # Build interleaved DataFrame for OriginPro:
        # Col A: Pentad
        # Cols B-I: Panel A (Mean1, SD1, Mean2, SD2, Mean3, SD3, Mean4, SD4)
        # Cols J-M: Panel B (PFZ1, PFZ2, PFZ3, PFZ4)
        out_df = pd.DataFrame({"Pentad": pentad_order}, index=pentad_order)

        for s in season_order:
            out_df[f"{s}"] = p_mean[s].round(4)
            out_df[f"{s}_SD"] = p_sd[s].round(4)

        for s in season_order:
            out_df[f"{s}_PFZ"] = p_pfz[s].round(2)

        out_df.reset_index(drop=True, inplace=True)
        out_df.to_excel(writer, sheet_name=sp_name[:31], index=False)
        print(f"Prepared 2-Panel OriginPro sheet: {sp_name[:31]}")

print(f"\nSaved to: {out_excel}")
