import glob
import os
import re

import pandas as pd

base_dir = r"C:\Users\ashik\Downloads\Thesis - Geofiles\main\05_Outputs_1996Jun_2026May"
out_excel = os.path.join(base_dir, "OriginPro_12Month_Calendar.xlsx")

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
month_map_num = {i + 1: m for i, m in enumerate(month_names)}

name_to_month = {
    "jan": "Jan",
    "january": "Jan",
    "feb": "Feb",
    "february": "Feb",
    "mar": "Mar",
    "march": "Mar",
    "apr": "Apr",
    "april": "Apr",
    "may": "May",
    "jun": "Jun",
    "june": "Jun",
    "jul": "Jul",
    "july": "Jul",
    "aug": "Aug",
    "august": "Aug",
    "sep": "Sep",
    "sept": "Sep",
    "september": "Sep",
    "oct": "Oct",
    "october": "Oct",
    "nov": "Nov",
    "november": "Nov",
    "dec": "Dec",
    "december": "Dec",
}


def parse_single_val_to_month(val):
    s = str(val).strip().lower()
    # Skip seasonal or pentad labels
    if any(
        k in s
        for k in [
            "monsoon",
            "winter",
            "overall",
            "pentad",
            "p1",
            "p2",
            "p3",
            "p4",
            "p5",
            "p6",
        ]
    ):
        return None

    # 1. Check for month names anywhere in string (e.g., "01_Jan", "Jan", "1996_Jun")
    for k, m_Val in name_to_month.items():
        if re.search(rf"\b{k}\b", s) or s.endswith(k) or s.startswith(k):
            return m_Val

    # 2. Check YYYY-MM or YYYY_MM or YYYYMM (e.g., "1996-06", "1996_06", "199606")
    m_date = re.match(r"^(?:19|20)\d{2}[-_/\s]?(\d{2})", s)
    if m_date:
        m_int = int(m_date.group(1))
        if 1 <= m_int <= 12:
            return month_map_num[m_int]

    # 3. Check pure integer 1..12
    if s.isdigit():
        m_int = int(s)
        if 1 <= m_int <= 12:
            return month_map_num[m_int]

    return None


def extract_month_series(df):
    # Check candidate identifier columns first
    first_cols = [
        c
        for c in df.columns
        if any(k in c.lower() for k in ["month", "period", "date", "time", "year"])
    ]
    other_cols = [c for c in df.columns if c not in first_cols]

    for col in first_cols + other_cols[:2]:
        mapped = df[col].apply(parse_single_val_to_month)
        # Valid monthly dataset must have all 12 months represented (or >=12 rows)
        if mapped.notna().sum() >= 12 and mapped.nunique() == 12:
            return mapped
    return None


def find_col(df, candidates):
    for c in candidates:
        if c in df.columns:
            return c
    for c in df.columns:
        for cand in candidates:
            if cand.lower() in c.lower():
                return c
    return None


species_dirs = sorted(
    [
        d
        for d in glob.glob(os.path.join(base_dir, "*"))
        if os.path.isdir(d) and os.path.basename(d)[0].isdigit()
    ]
)

pfz_dict = {"Month": month_names}
hsi_dict = {"Month": month_names}

for idx, sp_dir in enumerate(species_dirs):
    folder_name = os.path.basename(sp_dir)
    csv_dir = os.path.join(sp_dir, "04_Summary_CSVs")
    if not os.path.exists(csv_dir):
        continue

    all_csvs = sorted(glob.glob(os.path.join(csv_dir, "*.csv")))
    if idx == 0:
        print(f"CSVs inside {folder_name}/04_Summary_CSVs:")
        for f in all_csvs:
            tmp = pd.read_csv(f)
            print(
                f"  - {os.path.basename(f)} ({len(tmp)} rows) | First col values: {list(tmp.iloc[:5, 0])}"
            )

    found_monthly = False
    for csv_path in all_csvs:
        df = pd.read_csv(csv_path)
        month_series = extract_month_series(df)
        if month_series is not None:
            df["Month_Clean"] = month_series
            col_pfz = find_col(
                df,
                [
                    "High_Suit_Geom_Pct (>0.7)",
                    "Geom_PFZ_Pct (>0.7)",
                    "High_Suit_Geom_Pct",
                ],
            )
            col_mean = find_col(df, ["HSI_Geom_Mean", "Geom_Mean"])
            col_sd = find_col(df, ["HSI_Geom_SD", "Geom_SD"])

            short_sp = (
                folder_name.split("_", 1)[1]
                .replace("_Neritic", "")
                .replace("_Epipelagic", "")
                .replace("_Tuna", "")
            )
            grouped = df.groupby("Month_Clean")

            if col_pfz:
                pfz_dict[short_sp] = (
                    grouped[col_pfz].mean().reindex(month_names).round(2).values
                )
            if col_mean:
                hsi_dict[f"{short_sp}_Mean"] = (
                    grouped[col_mean].mean().reindex(month_names).round(4).values
                )
                if col_sd:
                    hsi_dict[f"{short_sp}_SD"] = (
                        grouped[col_sd].mean().reindex(month_names).round(4).values
                    )
                else:
                    hsi_dict[f"{short_sp}_SD"] = (
                        grouped[col_mean].std().reindex(month_names).round(4).values
                    )

            print(
                f"[OK] Loaded 12-month data for {short_sp} from {os.path.basename(csv_path)} ({len(df)} rows)"
            )
            found_monthly = True
            break

    if not found_monthly:
        print(f"[INFO] No 12-month CSV found in {folder_name}/04_Summary_CSVs.")

df_pfz = pd.DataFrame(pfz_dict)
df_hsi = pd.DataFrame(hsi_dict)

with pd.ExcelWriter(out_excel, engine="openpyxl") as writer:
    df_pfz.to_excel(writer, sheet_name="PFZ_Pct_12Month", index=False)
    df_hsi.to_excel(writer, sheet_name="Mean_HSI_12Month", index=False)

print(
    f"\nSaved workbook with {len(df_pfz.columns) - 1} species columns to:\n{out_excel}"
)
