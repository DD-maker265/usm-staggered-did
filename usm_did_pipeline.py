#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Universal School Meals (USM) staggered DiD pipeline
====================================================
One-file pipeline: data acquisition -> cleaning -> Callaway-Sant'Anna
estimation -> robustness -> figures.

Study design
------------
Exposure : US state policies continuing universal free school meals after the
           federal nationwide waiver expired (June 2022).
           Cohort g=2023 (SY2022-23 laws): CA, VT, ME
           Cohort g=2025 (SY2023-24 laws): MI, NM, MA
           NV = de-implementation case (state-funded SY2022-23 only, lapsed
           SY2023-24); analyzed separately, excluded from the main CS panel.
First stage  : USDA/FNS state average daily participation (ADP), NSLP & SBP,
               FY2019-2025, ln(ADP).
Second stage : Youth Risk Behavior Survey (YRBS) state-level dietary outcomes,
               survey cycles 2017-2025.
Estimator    : Callaway & Sant'Anna (2021) group-time ATT, doubly robust,
               not-yet-treated control group, universal base period,
               state-equal-weighted aggregate panel. Python package `differences`.

Data sources (all public)
-------------------------
1. YRBS State and Local Youth Risk Behavior Surveys (SADC), CDC.
   State ASCII (.dat) files for 2017/2019/2025 + Access (MDB) files for
   2021/2023, plus SAS input programs and documentation.
   https://www.cdc.gov/yrbs/dstr/index.html
   NOTE: two documented data-hazards handled below:
     (a) each cycle's state file is a CUMULATIVE pool of a site's full
         history (1991- ), so every record must be filtered by its own
         YEAR field; for each (state x true survey year) we keep the
         EARLIEST file release in which it appears (late-releasing
         years, e.g. VT-2017 appearing in the "2019" file, are thus
         recovered);
     (b) in the .dat releases the qnXX variables are CDC DERIVED
         binaries (1 = did not ..., 2 = did), whereas the 2021/2023 MDB
         releases contain RAW questionnaire items (1-7 frequency scales).
         Outcome derivations follow the release layout accordingly.
2. USDA FNS Program Data Tables ("Child Nutrition Tables"), state-level
   fiscal-year participation:
   https://www.fns.usda.gov/pd/child-nutrition-tables
   Files: 01slfypart (NSLP) / 08sbfypart (SBP), FY2021-2025 current +
   FY2019-2023 archived edition (Wayback copy shipped alongside).
   The script downloads the current editions from the FNS CDN
   (fns-prod.azureedge.us); the archived FY2019-2020 data must be placed
   manually (files: 01slfypart_old.xlsx, 08sbfypart_old.pdf) because the
   current tables only cover FY2021 onward.

Usage
-----
    python usm_did_pipeline.py --raw <dir-with-YRBS-and-USDA-files> \
                               --work <scratch-dir> --out <output-dir>
    Stages (--stages): 1=USDA panel, 2=YRBS panel, 3=first stage,
        4=second stage, 5=extended analyses (subgroup/BMI/placebo/NV),
        6=final figures.  Final figures are written as TIFF + PDF (600 dpi).

Expected raw files (see --check mode to verify):
    sadc_2017_state_a_m.dat, sadc_2017_state_n_z.dat,
    2017_sadc_states_a-m_sas_input_program.sas,
    sadc_2019_state_a_m.dat, sadc_2019_state_n_z.dat,
    "2019 SADC States A-M SAS Input Program.sas",
    sadc_2025_state_{a_d,e_h,m,n_p,q_t,u_z}.dat, 2025-SADC-SAS-Input-Program.sas,
    SADC_2021_State_{A_D,E_H,I_L,M_P,Q_T,U_Z}.zip,
    sadc_2023_state_{a_d,e_h,i_l,m,n_p,q_t,u_z}.zip,
    01slfypart-11.xlsx, 08sbfypart-11.xlsx          (current USDA tables)
    01slfypart_old.xlsx, 08sbfypart_old.pdf         (archived FY2019-2023)

Dependencies: pandas numpy openpyxl pypdf access_parser differences matplotlib
"""
from __future__ import annotations
import argparse
import re
import sys
import warnings
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

CYCLES = [2017, 2019, 2021, 2023, 2025]
COHORTS = {"CA": 2023, "ME": 2023, "VT": 2023, "MI": 2025, "NM": 2025, "MA": 2025}
EXCLUDE = {"NV", "NYA", "DC"}    # NV: de-implementation module; NYA: NY-excl-NYC duplicate
                                 # series; DC: universal-meal state with concurrent
                                 # administrative disruption in meal reporting (FY2023)
USPS = {"Alabama": "AL", "Alaska": "AK", "Arizona": "AZ", "Arkansas": "AR",
        "California": "CA", "Colorado": "CO", "Connecticut": "CT", "Delaware": "DE",
        "District of Columbia": "DC", "Florida": "FL", "Georgia": "GA", "Hawaii": "HI",
        "Idaho": "ID", "Illinois": "IL", "Indiana": "IN", "Iowa": "IA", "Kansas": "KS",
        "Kentucky": "KY", "Louisiana": "LA", "Maine": "ME", "Maryland": "MD",
        "Massachusetts": "MA", "Michigan": "MI", "Minnesota": "MN", "Mississippi": "MS",
        "Missouri": "MO", "Montana": "MT", "Nebraska": "NE", "Nevada": "NV",
        "New Hampshire": "NH", "New Jersey": "NJ", "New Mexico": "NM", "New York": "NY",
        "North Carolina": "NC", "North Dakota": "ND", "Ohio": "OH", "Oklahoma": "OK",
        "Oregon": "OR", "Pennsylvania": "PA", "Rhode Island": "RI", "South Carolina": "SC",
        "South Dakota": "SD", "Tennessee": "TN", "Texas": "TX", "Utah": "UT",
        "Vermont": "VT", "Virginia": "VA", "Washington": "WA", "West Virginia": "WV",
        "Wisconsin": "WI", "Wyoming": "WY"}

# YRBS outcome definitions per release layout (see module docstring, hazard (b))
OUTCOMES = {
    "F1_soda_any":    "Drank soda/pop >=1 time during past 7 days",
    "F2_soda_daily":  "Drank soda/pop >=1 time per day",
    "F3_bk_daily":    "Ate breakfast on all 7 days",
    "F4_bk_none":     "Ate breakfast on 0 days (2021-2025)",
    "F5_fruit_any":   "Ate fruit >=1 time during past 7 days",
    "F6_fruit_daily": "Ate fruit >=1 time per day (2021-2025)",
    "F7_veg_any":     "Ate other vegetables >=1 time during past 7 days",
    "F8_veg_daily":   "Ate other vegetables >=1 time per day",
}
# Estimation set: outcomes with >=60% cell coverage in their window
EST_OUTCOMES = ["F1_soda_any", "F3_bk_daily", "F2_soda_daily", "F5_fruit_any",
                "F7_veg_any", "F8_veg_daily", "F4_bk_none", "F6_fruit_daily"]

META_COLS = ["release", "year", "survyear", "state_code", "weight", "stratum", "psu",
             "record", "sex", "grade", "race4", "race7", "age", "bmi", "bmipct",
             "soda_raw", "bk_raw", "fruit_raw", "veg_raw", "sports_raw", "water_raw",
             "soda_daily_flag", "bk_daily_flag", "veg_daily_flag", "water3_flag",
             "bk_none_flag", "fruit_daily_flag"]

DAT_SPEC = {
    2017: dict(files=["sadc_2017_state_a_m.dat", "sadc_2017_state_n_z.dat"],
               sas="2017_sadc_states_a-m_sas_input_program.sas",
               raw=dict(soda="QN76", bkn="QN78", fruit="QN71", veg="QN75", sports="QNSPORTSDRINK"),
               derived=dict(soda_daily="QNSODA1", bk_daily="QNBK7DAY", veg_daily="QNVEG1", water3="QNWATER3")),
    2019: dict(files=["sadc_2019_state_a_m.dat", "sadc_2019_state_n_z.dat"],
               sas="2019 SADC States A-M SAS Input Program.sas",
               raw=dict(soda="QN75", bkn="QN77", fruit="QN70", veg="QN74", sports="QNSPORTSDRINK"),
               derived=dict(soda_daily="QNSODA1", bk_daily="QNBK7DAY", veg_daily="QNVEG1", water3="QNWATER3")),
    2025: dict(files=["sadc_2025_state_a_d.dat", "sadc_2025_state_e_h.dat", "sadc_2025_state_m.dat",
                      "sadc_2025_state_n_p.dat", "sadc_2025_state_q_t.dat", "sadc_2025_state_u_z.dat"],
               sas="2025-SADC-SAS-Input-Program.sas",
               raw=dict(soda="QN71", bkn=None, fruit="QN66", veg="QN70", sports="QNSPORTSDRINK"),
               derived=dict(soda_daily="QNSODA1", bk_daily="QNBK7DAY", veg_daily="QNVEG1",
                            water3="QNWATER3", bk_none="QN72", fruit_daily="QNFRUIT1")),
}
MDB_SPEC = {
    2021: dict(soda="q74", bkn="q76", fruit="q69", veg="q73", pattern="SADC_2021_State_*.zip"),
    2023: dict(soda="q74", bkn="q75", fruit="q69", veg="q73", pattern="sadc_2023_state_*.zip"),
}
USDA_URL = ("https://fns-prod.azureedge.us/sites/default/files/resource-files/{}")


# --------------------------------------------------------------------------
# Stage 0: helpers
# --------------------------------------------------------------------------
def get_positions(sas_path: Path) -> dict:
    """Parse column positions from a CDC SAS INPUT program."""
    text = sas_path.read_text(encoding="utf-8", errors="ignore")
    clean = re.sub(r"/\*.*?\*/", " ", text, flags=re.S)
    m = re.search(r"\bINPUT\b(.*?);", clean, flags=re.I | re.S)
    specs = re.findall(r"([A-Za-z_][A-Za-z0-9_]*)\s+\$?(\d+)\s*-\s*(\d+)", m.group(1))
    return {n.upper(): (int(a), int(b)) for n, a, b in specs}


def parse_int(s):
    s = s.strip()
    if s in ("", ".", "-"):
        return None
    try:
        return int(float(s))
    except ValueError:
        return None


def parse_float(s):
    s = s.strip()
    if not s:
        return None
    try:
        return float(s)
    except ValueError:
        return None


def derive_any(col):
    """any = response != 1; NA preserved. Works for raw 1-7 and derived 1/2."""
    out = col != 1
    out[col.isna()] = pd.NA
    return out


def derive_ge(col, val):
    out = col >= val
    out[col.isna()] = pd.NA
    return out


def derive_eq(col, val):
    out = col == val
    out[col.isna()] = pd.NA
    return out


def na_col(df):
    return pd.Series([pd.NA] * len(df), index=df.index)


def wald_pre_test(model):
    """Wald pre-trend test (works around a kwarg bug in differences 0.3.0)."""
    from differences.models.attgt.utility_ntl import wald_pre_test as _w
    return _w(model.results(to_dataframe=False)["full_sample"])


# --------------------------------------------------------------------------
# Stage 1: USDA participation panel (first stage)
# --------------------------------------------------------------------------
def build_usda_panel(raw: Path, out: Path, work: Path) -> pd.DataFrame:
    """Parse FNS state-level fiscal-year participation into a tidy panel."""
    import openpyxl
    from pypdf import PdfReader

    frames = []
    # (a) current editions: FY2021-2025
    for fn, prog in [("01slfypart-11.xlsx", "NSLP"), ("08sbfypart-11.xlsx", "SBP")]:
        p = raw / fn
        if not p.exists():
            p = work / fn
            import urllib.request
            print(f"  downloading {fn} from FNS CDN ...")
            urllib.request.urlretrieve(USDA_URL.format(fn), p)
        ws = openpyxl.load_workbook(p, read_only=True).active
        rows = list(ws.iter_rows(values_only=True))
        fys = {c: int(re.search(r"(\d{4})", str(v)).group(1))
               for c, v in enumerate(rows[2]) if re.search(r"FY\s?\d{4}", str(v or ""))}
        for r in rows[4:]:
            st = USPS.get(str(r[0] or "").strip())
            if not st:
                continue
            for c, fy in fys.items():
                v = r[c]
                frames.append({"state": st, "fy": fy, "program": prog, "adp":
                               None if v in (None, "--", "") else float(v), "edition": "current"})

    # (b) archived edition: FY2019-2023 (xlsx for NSLP, single-page pdf for SBP)
    p = raw / "01slfypart_old.xlsx"
    if p.exists():
        ws = openpyxl.load_workbook(p, read_only=True).active
        rows = list(ws.iter_rows(values_only=True))
        fys = {c: int(re.search(r"(\d{4})", str(v)).group(1))
               for c, v in enumerate(rows[2]) if re.search(r"FY\s?\d{4}", str(v or ""))}
        for r in rows[4:]:
            st = USPS.get(str(r[0] or "").strip())
            if not st:
                continue
            for c, fy in fys.items():
                v = r[c]
                frames.append({"state": st, "fy": fy, "program": "NSLP", "adp":
                               None if v in (None, "--", "") else float(v), "edition": "archive"})
    p = raw / "08sbfypart_old.pdf"
    if p.exists():
        txt = PdfReader(p).pages[0].extract_text()
        # NOTE: page footnotes may contain stray "FY 20xx" strings; the state
        # table header is always the FIRST run of consecutive FY labels.
        fys = [int(x) for x in re.findall(r"FY\s?(\d{4})", txt)]
        # keep the first contiguous ascending run
        run = [fys[0]]
        for x in fys[1:]:
            if x == run[-1] + 1:
                run.append(x)
            else:
                break
        fys = run
        for line in txt.splitlines():
            m = re.match(r"^([A-Za-z ]+?)\s+([\d,]+(?:\s+[\d,]+)+)\s*$", line.strip())
            if not m:
                continue
            st = USPS.get(m.group(1).strip())
            if not st:
                continue
            nums = [float(x.replace(",", "")) for x in m.group(2).split()]
            if len(nums) == len(fys):
                rows_ = [{"state": st, "fy": fy, "program": "SBP", "adp": v, "edition": "archive"}
                         for fy, v in zip(fys, nums)]
                frames.extend(rows_)

    panel = (pd.DataFrame(frames).dropna()
             .sort_values("edition")                       # current edition wins overlaps
             .drop_duplicates(subset=["state", "fy", "program"], keep="last")
             .query("fy >= 2019"))
    panel.to_csv(out / "usda_state_adp_2019_2025.csv", index=False)
    print(f"  USDA panel: {len(panel)} rows, FY={sorted(panel.fy.unique())}, "
          f"{panel.state.nunique()} states")
    return panel


# --------------------------------------------------------------------------
# Stage 2: YRBS individual-level panel (second stage)
# --------------------------------------------------------------------------
def extract_dat(release: int, raw: Path) -> pd.DataFrame:
    spec = DAT_SPEC[release]
    pos = get_positions(raw / spec["sas"])
    frames = []
    for fn in spec["files"]:
        p = raw / fn
        if not p.exists():
            print(f"  MISSING: {fn}")
            continue
        rows = []
        with open(p, encoding="utf-8", errors="ignore") as f:
            for line in f:
                code = line[:3].strip().upper()
                if not code or code == "XX":
                    continue
                true_year = parse_int(line[113:121])
                if true_year not in CYCLES:
                    continue                       # keep analysis-window years only
                if line[105:113].strip() not in ("2", "2.0"):
                    continue                       # state-level sites only (sitetypenum==2)
                w = parse_float(line[124:134])
                if w is None or w <= 0:
                    continue

                def cut(var):
                    a, b = pos[var]
                    return line[a - 1:b].strip()

                rows.append((
                    release, true_year, parse_float(line[121:124]), code, w,
                    line[134:142].strip(), line[142:150].strip(), line[150:158].strip(),
                    parse_int(line[161:164]), parse_int(line[164:167]),
                    parse_int(line[167:170]), parse_int(line[170:173]), parse_int(line[158:161]),
                    parse_float(line[189:197]), parse_float(line[197:205]),
                    parse_int(cut(spec["raw"]["soda"])),
                    parse_int(cut(spec["raw"]["bkn"])) if spec["raw"]["bkn"] else None,
                    parse_int(cut(spec["raw"]["fruit"])), parse_int(cut(spec["raw"]["veg"])),
                    parse_int(cut(spec["raw"]["sports"])), None,
                    parse_int(cut(spec["derived"]["soda_daily"])),
                    parse_int(cut(spec["derived"]["bk_daily"])),
                    parse_int(cut(spec["derived"]["veg_daily"])),
                    parse_int(cut(spec["derived"]["water3"])),
                    parse_int(cut(spec["derived"]["bk_none"])) if spec["derived"].get("bk_none") else None,
                    parse_int(cut(spec["derived"]["fruit_daily"])) if spec["derived"].get("fruit_daily") else None,
                ))
        df = pd.DataFrame(rows, columns=META_COLS)
        frames.append(df)
        print(f"  [{release}] {fn}: {len(df):,} rows")
    return pd.concat(frames, ignore_index=True)


def extract_mdb(release: int, raw: Path, work: Path) -> pd.DataFrame:
    from access_parser import AccessParser
    spec = MDB_SPEC[release]
    frames = []
    for zp in sorted(raw.glob(spec["pattern"])):
        with zipfile.ZipFile(zp) as zf:
            member = zf.namelist()[0]
            target = work / member
            if not target.exists():
                target.write_bytes(zf.read(member))
        data = AccessParser(str(target)).parse_table("SADCQ")
        n = len(data["record"])

        def col(name):
            for k in data:
                if k.lower() == name.lower():
                    return data[k]
            return [None] * n

        def to_num(lst):
            return pd.to_numeric(pd.Series(lst), errors="coerce")

        raw_year = to_num(col("year"))
        site_type = to_num(col("sitetypenum"))
        keep = raw_year.isin(CYCLES) & (site_type == 2)
        df = pd.DataFrame({
            "release": release, "year": raw_year[keep].astype("Int64"), "survyear": None,
            "state_code": [str(x).strip().upper() for x in pd.Series(col("sitecode"))[keep]],
            "weight": to_num(col("weight"))[keep],
            "stratum": list(pd.Series(col("stratum"))[keep]),
            "psu": list(pd.Series(col("PSU"))[keep]),
            "record": list(pd.Series(col("record"))[keep]),
            "sex": to_num(col("sex"))[keep], "grade": to_num(col("grade"))[keep],
            "race4": to_num(col("race4"))[keep], "race7": to_num(col("race7"))[keep],
            "age": to_num(col("age"))[keep], "bmi": to_num(col("bmi"))[keep],
            "bmipct": to_num(col("bmipct"))[keep],
            "soda_raw": to_num(col(spec["soda"]))[keep],
            "bk_raw": to_num(col(spec["bkn"]))[keep],
            "fruit_raw": to_num(col(spec["fruit"]))[keep],
            "veg_raw": to_num(col(spec["veg"]))[keep],
            "sports_raw": to_num(col("qsportsdrink"))[keep],
            "water_raw": to_num(col("qwater"))[keep],
            "soda_daily_flag": None, "bk_daily_flag": None, "veg_daily_flag": None,
            "water3_flag": None, "bk_none_flag": None, "fruit_daily_flag": None,
        })
        frames.append(df)
        print(f"  [{release}] {member}: {len(df):,} rows")
    return pd.concat(frames, ignore_index=True)


def harmonize(pool: pd.DataFrame) -> pd.DataFrame:
    """Derive analysis outcomes following each RELEASE's layout (raw vs derived)."""
    df = pool.copy()

    def norm_str(v):
        if v is None:
            return None
        if isinstance(v, bytes):
            return v.decode("utf-8", errors="ignore").strip()
        return str(v).strip()

    for c in ["state_code", "stratum", "psu", "record"]:
        df[c] = [norm_str(v) for v in df[c]]
    df["weight"] = pd.to_numeric(df["weight"], errors="coerce")
    df = df[df["weight"] > 0]

    # any-type outcomes are coding-invariant (raw 1-7 or derived binary)
    df["F1_soda_any"] = derive_any(df["soda_raw"])
    df["F5_fruit_any"] = derive_any(df["fruit_raw"])
    df["F7_veg_any"] = derive_any(df["veg_raw"])

    mdb = df["release"].isin([2021, 2023])
    if mdb.any():
        sub = df[mdb]
        df.loc[mdb, "F2_soda_daily"] = derive_ge(sub["soda_raw"], 4)
        df.loc[mdb, "F3_bk_daily"] = derive_eq(sub["bk_raw"], 8)
        df.loc[mdb, "F4_bk_none"] = derive_eq(sub["bk_raw"], 1)
        df.loc[mdb, "F6_fruit_daily"] = derive_ge(sub["fruit_raw"], 4)
        df.loc[mdb, "F8_veg_daily"] = derive_ge(sub["veg_raw"], 4)
        df.loc[mdb, "F10_water3"] = derive_ge(sub["water_raw"], 6)
    dat = ~mdb
    if dat.any():
        sub = df[dat]
        df.loc[dat, "F2_soda_daily"] = derive_eq(sub["soda_daily_flag"], 1)
        df.loc[dat, "F3_bk_daily"] = derive_eq(sub["bk_daily_flag"], 1)
        df.loc[dat, "F8_veg_daily"] = derive_eq(sub["veg_daily_flag"], 1)
        r2025 = df["release"] == 2025
        if r2025.any():
            sub25 = df[r2025]
            df.loc[r2025, "F6_fruit_daily"] = derive_eq(sub25["fruit_daily_flag"], 1)
            df.loc[r2025, "F4_bk_none"] = derive_eq(sub25["bk_none_flag"], 1)
        # 2017/2019 .dat: fruit-daily unavailable (derived qnfr* pools juice with
        # fruit) and breakfast-none not derived -> remain NA (see docstring hazard (b))
    return df


def build_yrbs_panel(raw: Path, work: Path, out: Path) -> pd.DataFrame:
    pool = pd.concat([harmonize(extract_dat(r, raw)) for r in (2017, 2019, 2025)]
                     + [harmonize(extract_mdb(r, raw, work)) for r in (2021, 2023)],
                     ignore_index=True)
    # cell-level dedup: for each (state x true year) keep the EARLIEST release
    pool = pool.sort_values("release")
    first = pool.groupby(["state_code", "year"])["release"].min().rename("release")
    panel = pool.merge(first.reset_index(), on=["state_code", "year", "release"], how="inner")
    panel["cycle"] = panel["year"]
    panel = panel[panel["cycle"].isin(CYCLES)]
    panel.to_parquet(out / "yrbs_panel.parquet", index=False)
    print(f"  YRBS panel: {len(panel):,} rows, "
          f"{panel.groupby(['state_code', 'cycle']).ngroups} state-x-cycle cells")
    return panel


def aggregate_states(panel: pd.DataFrame, out: Path) -> pd.DataFrame:
    rows = []
    for (cycle, code), g in panel.groupby(["cycle", "state_code"]):
        r = {"cycle": int(cycle), "state_code": code, "n": len(g)}
        for f in list(OUTCOMES) + ["F10_water3"]:
            asked = g[f].notna()
            a = int(asked.sum())
            r[f + "_n"] = a
            r[f + "_prev"] = (100 * (g.loc[asked, f] == True).sum() / a) if a else np.nan
        rows.append(r)
    agg = pd.DataFrame(rows)
    agg.to_parquet(out / "state_cycle_aggregates.parquet", index=False)
    return agg


# --------------------------------------------------------------------------
# Stage 3: estimation
# --------------------------------------------------------------------------
def run_cs(agg: pd.DataFrame, formula: str, drop_cycles=(), cohort_map=None,
           index_cols=("state_code", "cycle"), unit_col="state_code"):
    """Fit one CS model on an aggregate panel; return (model, tables dict)."""
    from differences import ATTgt
    d = agg[~agg[unit_col].isin(EXCLUDE)].copy()
    if drop_cycles:
        d = d[~d[index_cols[1]].isin(drop_cycles)]
    d["cohort"] = d[unit_col].map(cohort_map or COHORTS)
    d = d.set_index(list(index_cols)).sort_index()
    m = ATTgt(data=d, cohort_column="cohort", base_period="universal")
    m.fit(formula=formula, est_method="dr", control_group="not_yet_treated",
          progress_bar=False)
    return m, {"group_time": m.aggregate("group_time"),
               "event": m.aggregate("event"),
               "overall": m.aggregate("simple", overall=True),
               "pretest": wald_pre_test(m)}


def second_stage(agg: pd.DataFrame, out: Path):
    print("\n[Stage 4] Second stage: YRBS dietary outcomes")
    overall_rows = []
    for f in EST_OUTCOMES:
        d = agg.copy()
        d.loc[d[f + "_n"] < 100, f + "_prev"] = np.nan   # pre-declared availability rule
        m, t = run_cs(d, f + "_prev")
        t["group_time"].to_csv(out / f"cs_{f}_group_time.csv")
        t["event"].to_csv(out / f"cs_{f}_event_time.csv")
        att = float(t["overall"].iloc[0, 0])
        se = float(t["overall"].iloc[0, 1])
        overall_rows.append({"outcome": f, "label": OUTCOMES[f], "ATT": att,
                             "se": se, "lo": float(t["overall"].iloc[0, 2]),
                             "hi": float(t["overall"].iloc[0, 3])})
        print(f"  {f:16s} ATT = {att:+6.2f} pp (SE {se:.2f})  pre-trend p = {t['pretest']['p_value']:.3f}")
    pd.DataFrame(overall_rows).to_csv(out / "second_stage_overall.csv", index=False)
    # robustness: drop COVID-distorted 2021 cycle (not-yet-treated controls,
    # states with >=2 remaining cycles -- matches manuscript Table 2);
    # never-treated-only control group (main sample)
    for tag, drop, cg in [("drop2021", (2021,), "not_yet_treated"),
                          ("nevertreated", (), "never_treated")]:
        for f in ["F1_soda_any", "F3_bk_daily"]:
            d = agg.copy()
            if drop:
                d = d[~d["cycle"].isin(drop)]
                waves = d.groupby("state_code")["cycle"].nunique()
                d = d[d["state_code"].isin(waves[waves >= 2].index)]
            d.loc[d[f + "_n"] < 100, f + "_prev"] = np.nan
            from differences import ATTgt
            dd = d[~d["state_code"].isin(EXCLUDE)].copy()
            dd["cohort"] = dd["state_code"].map(COHORTS)
            dd = dd.set_index(["state_code", "cycle"]).sort_index()
            m = ATTgt(data=dd, cohort_column="cohort", base_period="universal")
            m.fit(formula=f + "_prev", est_method="dr",
                  control_group=cg, progress_bar=False)
            ov = m.aggregate("simple", overall=True)
            att = float(ov.iloc[0, 0]); se = float(ov.iloc[0, 1])
            print(f"  [{tag}] {f:16s} ATT = {att:+6.2f} pp (SE {se:.2f})")


def first_stage(usda: pd.DataFrame, out: Path):
    print("\n[Stage 3] First stage: USDA participation")
    results = []
    fy_cohorts = {k: (2023 if v == 2023 else 2024) for k, v in COHORTS.items()}
    for sample in ("full", "clean"):
        # clean = pandemic-affected FY2020-2021 removed from the estimation
        # window (point estimates unchanged; reported event study uses clean)
        for prog in ["NSLP", "SBP"]:
            d = usda[(usda["program"] == prog)].copy()
            d["y"] = np.log(d["adp"])
            m, t = run_cs(d, "y", cohort_map=fy_cohorts,
                          index_cols=("state", "fy"), unit_col="state",
                          drop_cycles=(2020, 2021) if sample == "clean" else ())
            tag = "" if sample == "full" else "_clean"
            t["group_time"].to_csv(out / f"usda_{prog}{tag}_group_time.csv")
            t["event"].to_csv(out / f"usda_{prog}{tag}_event_time.csv")
            att = float(t["overall"].iloc[0, 0]); se = float(t["overall"].iloc[0, 1])
            rel = 100 * (np.exp(att) - 1)
            results.append({"program": prog, "sample": sample, "ATT_log": att,
                            "se": se, "rel_pct": rel,
                            "pre_p": t["pretest"]["p_value"]})
            print(f"  [{sample}] {prog}: ATT = {att:+.4f} (SE {se:.4f}) = {rel:+.1f}%  "
                  f"pre-trend p = {t['pretest']['p_value']:.4f}")
    pd.DataFrame(results).to_csv(out / "usda_first_stage_summary.csv", index=False)


# --------------------------------------------------------------------------
# Stage 4: figures
# --------------------------------------------------------------------------
def _style_ax(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.grid(True, axis="y", color="#e7e7e7", linewidth=0.8)
    ax.spines["left"].set_color("#c2c2c2")
    ax.spines["bottom"].set_color("#c2c2c2")
    ax.tick_params(colors="#666666", labelsize=9)
    for lbl in ax.get_xticklabels() + ax.get_yticklabels():
        lbl.set_color("#191919")


# --------------------------------------------------------------------------
# Stage 5: extended analyses -- subgroup dose-response, BMI, placebo, Nevada
# --------------------------------------------------------------------------
Z95 = 1.959963985


def _fit_cs_ext(agg: pd.DataFrame, formula: str, out_prefix: str | None = None,
                out: Path | None = None):
    """CS fit (DR / not-yet-treated / universal base) on an extended-analysis
    aggregate panel indexed by (state, year). Returns (att, se, pre_p, model)."""
    from differences import ATTgt
    from differences.models.attgt.utility_ntl import wald_pre_test as _wald
    d = agg[~agg["state"].isin(EXCLUDE)].copy()
    d["cohort"] = d["state"].map(COHORTS)
    dd = d.set_index(["state", "year"]).sort_index()
    m = ATTgt(data=dd, cohort_column="cohort", base_period="universal")
    m.fit(formula=formula, est_method="dr", control_group="not_yet_treated",
          progress_bar=False)
    if out_prefix and out is not None:
        m.aggregate("group_time").to_csv(out / f"{out_prefix}_group_time.csv")
    ov = m.aggregate("simple", overall=True)
    wt = _wald(m.results(to_dataframe=False)["full_sample"])
    return float(ov.iloc[0, 0]), float(ov.iloc[0, 1]), wt["p_value"], m


def run_placebo(raw: Path, work: Path, out: Path):
    """Pre-specified placebo outcome: rarely/never wore a seat belt.
    Item position: QN8 (.dat releases) / q8 (2021/2023 MDB releases)."""
    from access_parser import AccessParser
    placebo_csv = out / "placebo_seatbelt_group_time.csv"
    if placebo_csv.exists():
        print("  placebo: results present, skipping extraction")
        return
    POS_FILES = {2017: ("2017_sadc_states_a-m_sas_input_program.sas",
                        "sadc_2017_state_a_m.dat", "sadc_2017_state_n_z.dat"),
                 2019: ("2019 SADC States A-M SAS Input Program.sas",
                        "sadc_2019_state_a_m.dat", "sadc_2019_state_n_z.dat"),
                 2025: ("2025-SADC-SAS-Input-Program.sas", "sadc_2025_state_a_d.dat",
                        "sadc_2025_state_e_h.dat", "sadc_2025_state_m.dat",
                        "sadc_2025_state_n_p.dat", "sadc_2025_state_q_t.dat",
                        "sadc_2025_state_u_z.dat")}

    def get_positions(fn: str) -> dict:
        text = (raw / fn).read_text(encoding="utf-8", errors="ignore")
        clean = re.sub(r"/\*.*?\*/", " ", text, flags=re.S)
        m = re.search(r"\bINPUT\b(.*?);", clean, flags=re.I | re.S)
        return {n.upper(): (int(a), int(b)) for n, a, b in
                re.findall(r"([A-Za-z_][A-Za-z0-9_]*)\s+\$?(\d+)\s*-\s*(\d+)", m.group(1))}

    sb_rows = []
    for rel, (sas, *dats) in POS_FILES.items():
        pos = get_positions(sas)
        var = "QN8" if rel in (2017, 2019) else "QN7"
        a, b = pos[var]
        for fn in dats:
            with open(raw / fn, encoding="utf-8", errors="ignore") as f:
                for line in f:
                    code = line[:3].strip().upper()
                    if not code or code == "XX":
                        continue
                    ty = line[113:121].strip()
                    if ty not in ("2017", "2019", "2021", "2023", "2025"):
                        continue
                    if line[105:113].strip() not in ("2", "2.0"):
                        continue
                    try:
                        w = float(line[124:134])
                    except ValueError:
                        continue
                    if w <= 0:
                        continue
                    v = line[a - 1:b].strip()
                    sb_rows.append({"release": rel, "year": int(ty), "state": code,
                                    "weight": w,
                                    "sb": (1 if v == "1" else (0 if v == "2" else None))})
    for rel in (2021, 2023):
        spec = MDB_SPEC[rel]
        for zp in sorted(raw.glob(spec["pattern"])):
            with zipfile.ZipFile(zp) as zf:
                member = zf.namelist()[0]
                target = work / member
                if not target.exists():
                    target.write_bytes(zf.read(member))
            data = AccessParser(str(target)).parse_table("SADCQ")

            def col(nm):
                for k in data:
                    if k.lower() == nm.lower():
                        return data[k]
                return [None] * len(data["record"])

            for st, yr, w, q8 in zip(col("sitecode"), col("year"),
                                     col("weight"), col("q8")):
                try:
                    fy = int(float(yr))
                except (TypeError, ValueError):
                    continue
                if fy not in (2021, 2023):
                    continue
                try:
                    w = float(w)
                except (TypeError, ValueError):
                    continue
                if w <= 0:
                    continue
                try:
                    q8v = int(float(q8))
                except (TypeError, ValueError):
                    continue
                sb_rows.append({"release": rel, "year": fy,
                                "state": str(st).strip().upper(), "weight": w,
                                "sb": None if q8v == 0 else (1 if q8v <= 2 else 0)})
    sb = pd.DataFrame(sb_rows)
    sb = sb[(sb["year"] >= 2017) & (sb["state"] != "NV") & (sb["state"] != "NYA")]
    sb_first = sb.sort_values("release").drop_duplicates(
        subset=["state", "year", "weight"], keep="first")
    agg_sb = sb_first.groupby(["state", "year"]).apply(
        lambda g: pd.Series({"n": len(g), "sb_prev": 100 * g["sb"].dropna().mean()}),
        include_groups=False).reset_index()
    agg_sb = agg_sb[agg_sb["n"] >= 100]
    print(f"  placebo cells: {len(agg_sb)}")
    att, se, pp, m = _fit_cs_ext(agg_sb, "sb_prev", "placebo_seatbelt", out)
    print(f"  placebo seat belt: ATT = {att:+.2f} pp (SE {se:.2f})  "
          f"pre-trend p = {pp:.5f}")


def extended_analyses(panel: pd.DataFrame, raw: Path, work: Path, out: Path):
    print("\n[Stage 5] Extended analyses: placebo / BMI / subgroup / Nevada")
    run_placebo(raw, work, out)

    # ---- BMI: overweight (>=85th) and obesity (>=95th) --------------------
    ok = panel["bmipct"].notna()
    panel.loc[ok, "overweight"] = panel.loc[ok, "bmipct"] >= 85
    panel.loc[ok, "obese"] = panel.loc[ok, "bmipct"] >= 95
    bmi = panel[ok & ~panel["state_code"].isin(EXCLUDE)]
    rows = []
    for (st, cy), g in bmi.groupby(["state_code", "cycle"]):
        rows.append({"state": st, "year": int(cy), "n": len(g),
                     "ow_prev": 100 * g["overweight"].mean(),
                     "ob_prev": 100 * g["obese"].mean()})
    agg_bmi = pd.DataFrame(rows)
    agg_bmi = agg_bmi[agg_bmi["n"] >= 100]
    print(f"  BMI cells: {len(agg_bmi)}")
    bmi_res = []
    for oc, nm in [("ow_prev", "overweight (>=85th)"),
                   ("ob_prev", "obesity (>=95th)")]:
        att, se, pp, m = _fit_cs_ext(agg_bmi, oc, f"bmi_{oc}", out)
        lo, hi = att - Z95 * se, att + Z95 * se
        bmi_res.append({"outcome": oc, "ATT": round(att, 2), "se": round(se, 2),
                        "lo": round(lo, 2), "hi": round(hi, 2), "pre_p": round(pp, 3)})
        print(f"  BMI {nm}: ATT = {att:+.2f} pp (SE {se:.2f})  pre-trend p = {pp:.3f}")
    pd.DataFrame(bmi_res).to_csv(out / "bmi_results.csv", index=False)

    # ---- individual-level subgroups ---------------------------------------
    OUT4 = ["F1_soda_any", "F3_bk_daily", "F5_fruit_any", "F7_veg_any"]
    SUBGROUPS = [("Hispanic", panel["race4"] == 4), ("Black", panel["race4"] == 3),
                 ("White", panel["race4"] == 1), ("Female", panel["sex"] == 2),
                 ("Male", panel["sex"] == 1),
                 ("Grade 9-10", panel["grade"].isin([1, 2])),
                 ("Grade 11-12", panel["grade"].isin([3, 4]))]
    core = ~panel["state_code"].isin(EXCLUDE)
    sg_rows = []
    for name, mask in SUBGROUPS:
        sub = panel[mask & core]
        for (st, cy), g in sub.groupby(["state_code", "cycle"]):
            r = {"subgroup": name, "state": st, "year": int(cy), "n": len(g)}
            for f in OUT4:
                asked = g[f].notna()
                na = int(asked.sum())
                r[f] = (100 * (g.loc[asked, f] == True).sum() / na) if na >= 100 else np.nan
            sg_rows.append(r)
    sg = pd.DataFrame(sg_rows)
    sg.to_csv(out / "subgroup_cells.csv", index=False)
    res = []
    for name in sg["subgroup"].unique():
        for f in OUT4:
            d = sg[sg["subgroup"] == name].copy()
            try:
                att, se, pp, _ = _fit_cs_ext(d, f)
                res.append({"subgroup": name, "outcome": f, "ATT": round(att, 2),
                            "se": round(se, 2), "pre_p": round(pp, 3)})
                print(f"  {name:12s} {f:14s}: ATT = {att:+.2f} (SE {se:.2f})  "
                      f"pre-trend p = {pp:.3f}")
            except Exception as e:
                print(f"  {name} {f}: failed ({str(e)[:60]})")
    pd.DataFrame(res).to_csv(out / "subgroup_results.csv", index=False)

    # ---- Nevada de-implementation (descriptive DiD vs 2021) ----------------
    nv = panel[panel["state_code"] == "NV"]
    donor_states = [s for s in panel["state_code"].unique()
                    if s not in ("NV", "NYA") and s not in COHORTS]
    donor = panel[panel["state_code"].isin(donor_states)]

    def pv(df, f):
        a = df[f].notna()
        return (100 * (df.loc[a, f] == True).sum() / a.sum()) if a.sum() >= 100 else np.nan

    res_nv = []
    for f in ["F1_soda_any", "F3_bk_daily", "F5_fruit_any"]:
        for cy in [2023, 2025]:
            dif = (pv(nv[nv["cycle"] == cy], f) - pv(donor[donor["cycle"] == cy], f)) \
                - (pv(nv[nv["cycle"] == 2021], f) - pv(donor[donor["cycle"] == 2021], f))
            res_nv.append({"outcome": f, "cycle": cy,
                           "NV_prev": round(pv(nv[nv["cycle"] == cy], f), 1),
                           "donor_prev": round(pv(donor[donor["cycle"] == cy], f), 1),
                           "DiD_vs_2021_pp": round(dif, 2)})
    pd.DataFrame(res_nv).to_csv(out / "nv_exploratory.csv", index=False)
    print("  Nevada module written (nv_exploratory.csv)")


# --------------------------------------------------------------------------
# Stage 6: final figures (TIFF + PDF, 600 dpi)
# --------------------------------------------------------------------------
def make_figures(usda: pd.DataFrame, out: Path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

    BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
    INK, SUB, GRID, BASEC = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
    MINUS = "\u2212"
    plt.rcParams.update({"font.family": "Arial", "font.size": 9,
                         "pdf.fonttype": 42, "ps.fonttype": 42})

    def save(fig, name):
        fig.savefig(out / f"{name}.tiff", dpi=600, bbox_inches="tight")
        fig.savefig(out / f"{name}.pdf", bbox_inches="tight")
        plt.close(fig)
        print(f"  saved {name} (.tiff + .pdf)")

    def style_ax(ax, xgrid=False):
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.grid(True, axis="y", color=GRID, linewidth=0.8)
        if xgrid:
            ax.grid(True, axis="x", color=GRID, linewidth=0.8)
            ax.grid(False, axis="y")
        ax.spines["left"].set_color(BASEC); ax.spines["bottom"].set_color(BASEC)
        ax.tick_params(colors=SUB, labelsize=8.5)
        for l in ax.get_xticklabels() + ax.get_yticklabels():
            l.set_color(INK)

    def read_event(fn):
        ev = pd.read_csv(fn, header=[0, 1, 2])
        ev.columns = ["rel", "att", "se", "lo", "hi", "sig"][:ev.shape[1]]
        for c in ev.columns:
            ev[c] = pd.to_numeric(ev[c], errors="coerce")
        return ev.dropna(subset=["rel", "att"]).sort_values("rel")

    # ---- Figure 1: (A) participation event study + (B) outcome forest ----
    NAMES = {"F1_soda_any": "Any soda (past 7 d)", "F3_bk_daily": "Breakfast all 7 d",
             "F2_soda_daily": "Soda \u22651 time/d", "F5_fruit_any": "Any fruit (past 7 d)",
             "F7_veg_any": "Any vegetables (past 7 d)",
             "F8_veg_daily": "Vegetables \u22651 time/d", "F4_bk_none": "Breakfast 0 d",
             "F6_fruit_daily": "Fruit \u22651 time/d"}
    ORDER = ["F1_soda_any", "F3_bk_daily", "F2_soda_daily", "F5_fruit_any",
             "F7_veg_any", "F8_veg_daily", "F4_bk_none", "F6_fruit_daily"]
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.95))
    ax = axes[0]
    for prog, c, lbl in [("NSLP", BLUE, "NSLP (lunch)"), ("SBP", ORANGE, "SBP (breakfast)")]:
        ev = read_event(out / f"usda_{prog}_clean_event_time.csv")
        ax.plot(ev["rel"].values, ev["att"].values, "o-", color=c, linewidth=2.0,
                markersize=6, label=lbl)
        ax.fill_between(ev["rel"].values, ev["lo"].values, ev["hi"].values,
                        color=c, alpha=0.12, linewidth=0)
    ax.axhline(0, color=BASEC, linewidth=0.9)
    ax.axvline(0, color=GRID, linewidth=0.9, linestyle="--")
    ax.set_xlabel("Years since policy implementation", fontsize=9, color=INK)
    ax.set_ylabel("ATT on ln(ADP)", fontsize=9, color=INK)
    ax.set_ylim(-0.32, 0.40); ax.set_xticks(range(-5, 3))
    style_ax(ax)
    ax.legend(frameon=False, fontsize=8, loc="lower right", borderaxespad=0.2)
    ax = axes[1]
    fa = pd.read_csv(out / "second_stage_overall.csv").set_index("outcome").loc[ORDER]
    y = np.arange(len(fa))[::-1]
    ax.axvline(0, color=BASEC, linewidth=0.9)
    ax.vlines(fa["lo"], y - 0.12, y + 0.12, color=BLUE, linewidth=1.1)
    ax.vlines(fa["hi"], y - 0.12, y + 0.12, color=BLUE, linewidth=1.1)
    ax.hlines(y, fa["lo"], fa["hi"], color=BLUE, linewidth=1.8)
    ax.plot(fa["ATT"], y, "o", color=BLUE, markersize=6.5)
    ax.set_yticks(y)
    ax.set_yticklabels([NAMES[f] for f in fa.index], fontsize=8.5, color=INK)
    ax.set_xlabel("Estimated ATT (percentage points)", fontsize=9, color=INK)
    style_ax(ax, xgrid=True)
    fig.tight_layout(pad=0.5, w_pad=2.2)   # panel layout fixed; do not move panels
    # panel letters: A at figure left, B aligned to the LEFT EDGE of panel B
    fig.text(0.005, 0.985, "A", fontsize=13, fontweight="bold", color=INK,
             ha="left", va="top")
    fig.canvas.draw()
    _bb = axes[1].get_tightbbox(fig.canvas.get_renderer())
    _xb = _bb.transformed(fig.transFigure.inverted()).x0 - 0.005
    fig.text(_xb, 0.985, "B", fontsize=13, fontweight="bold", color=INK,
             ha="left", va="top")
    save(fig, "fig1_participation_diet")

    # ---- Figure 2: event studies for the two primary outcomes -------------
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.95))
    for ax, f, nm, ylim in [(axes[0], "F1_soda_any", "Any soda consumption", (-14, 14)),
                            (axes[1], "F3_bk_daily", "Breakfast on all 7 days", (-14, 14))]:
        ev = read_event(out / f"cs_{f}_event_time.csv")
        ax.axhline(0, color=BASEC, linewidth=0.9)
        ax.axvline(0, color=GRID, linewidth=0.9, linestyle="--")
        ax.plot(ev["rel"].values, ev["att"].values, "o-", color=AQUA, linewidth=2.0,
                markersize=6)
        ax.fill_between(ev["rel"].values, ev["lo"].values, ev["hi"].values,
                        color=AQUA, alpha=0.12, linewidth=0)
        ax.set_xlabel("Years since policy implementation", fontsize=9, color=INK)
        ax.set_ylabel("ATT (pp)", fontsize=9, color=INK)
        ax.set_ylim(*ylim); ax.set_xticks(range(-1, 4))
        ax.text(0.03, 0.03, nm, transform=ax.transAxes, fontsize=8.5, color=SUB,
                ha="left", va="bottom")
        style_ax(ax)
    fig.tight_layout(pad=0.5, w_pad=2.0)
    fig.text(0.005, 0.985, "A", fontsize=13, fontweight="bold", color=INK,
             ha="left", va="top")
    fig.text(0.545, 0.985, "B", fontsize=13, fontweight="bold", color=INK,
             ha="left", va="top")
    save(fig, "fig2_main_events")

    # ---- Supplemental Figure S1: analysis pipeline (vertical flow) --------
    fig, ax = plt.subplots(figsize=(5.8, 4.7))
    ax.set_xlim(2, 98); ax.set_ylim(0, 100); ax.axis("off")
    FILL_P, EDGE_P = "#EDF3FA", "#7FA6CE"   # process boxes
    FILL_D, EDGE_D = "#F3F6F9", "#9FB2C4"   # data-source boxes
    FILL_R, EDGE_R = "#FDF0E7", "#E2A57C"   # result boxes
    ARROW = "#8A8A8A"

    def box(cx, cy, w, h, title, detail, fill, edge, tfs=8.2, dfs=7.0):
        ax.add_patch(FancyBboxPatch((cx - w / 2, cy - h / 2), w, h,
                     boxstyle="round,pad=0,rounding_size=1.4",
                     facecolor=fill, edgecolor=edge, linewidth=1.0, zorder=2))
        ax.text(cx, cy + h * 0.28, title, ha="center", va="center", fontsize=tfs,
                color=INK, fontweight="bold", zorder=3)
        ax.text(cx, cy - h * 0.12, detail, ha="center", va="center", fontsize=dfs,
                color=SUB, zorder=3, linespacing=1.45)

    def arrow(p0, p1):
        ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=11,
                     color=ARROW, linewidth=1.2, zorder=1, shrinkA=0, shrinkB=0))

    box(27, 90, 42, 12, "CDC SADC state YRBS", "2017\u20132025, biennial cycles",
        FILL_D, EDGE_D)
    box(73, 90, 42, 12, "USDA FNS state ADP", "FY2019\u20132025", FILL_D, EDGE_D)
    arrow((27, 84), (27, 78.5)); arrow((73, 84), (73, 78.5))
    box(50, 71, 66, 15, "Harmonization",
        "cumulative-pool filter by embedded survey year;\nearliest-release deduplication",
        FILL_P, EDGE_P)
    arrow((50, 63.5), (50, 57.5))
    box(50, 49.5, 66, 16, "Analysis panels",
        "44 states \u00d7 172 diet cells (710,217 respondents);\n49 states \u00d7 FY2019\u20132025, outcome ln(ADP)",
        FILL_P, EDGE_P)
    arrow((50, 41.5), (50, 35.5))
    box(50, 28.5, 66, 14, "Callaway\u2013Sant\u2019Anna ATTgt",
        "doubly robust \u00b7 not-yet-treated controls \u00b7 universal base", FILL_P, EDGE_P)
    arrow((50, 21.5), (27, 15.5)); arrow((50, 21.5), (73, 15.5))
    box(27, 8.5, 42, 14, "First stage: participation", "+10.5% NSLP \u00b7 +18.5% SBP",
        FILL_R, EDGE_R)
    box(73, 8.5, 42, 14, "Second stage: dietary behaviors", "null across 8 outcomes",
        FILL_R, EDGE_R)
    save(fig, "figS1_analysis_pipeline")

    # ---- Supplemental Figure S2: subgroup forest (NEJM style) -------------
    sg = pd.read_csv(out / "subgroup_results.csv")
    GROUPS = [("Race/ethnicity", [("Hispanic", "Hispanic"), ("Black", "Black"),
                                 ("White", "White")]),
              ("Sex", [("Female", "Female"), ("Male", "Male")]),
              ("Grade", [("Grade 9-10", "Grades 9\u201310"),
                         ("Grade 11-12", "Grades 11\u201312")])]
    rows = []
    for gname, members in GROUPS:
        rows.append({"kind": "head", "lab": gname})
        for key, lab in members:
            r = sg[(sg["subgroup"] == key) & (sg["outcome"] == "F1_soda_any")].iloc[0]
            rows.append({"kind": "row", "lab": lab, "att": float(r["ATT"]),
                         "lo": float(r["ATT"] - Z95 * r["se"]),
                         "hi": float(r["ATT"] + Z95 * r["se"])})
    n = len(rows)

    def mnum(v):
        return f"{v:.1f}".replace("-", MINUS)

    fig, ax = plt.subplots(figsize=(5.6, 3.0))
    ys = np.arange(n)[::-1] + 0.5
    xtxt = 12.6
    ax.set_xlim(-5.6, 17.0); ax.set_ylim(-0.3, n + 0.3)
    ax.axvline(0, color=BASEC, linewidth=0.9, linestyle="--", zorder=1)
    ylabels = []
    for yy, rr in zip(ys, rows):
        if rr["kind"] == "head":
            ylabels.append((rr["lab"], True))
        else:
            ylabels.append(("   " + rr["lab"], False))
            ax.hlines(yy, rr["lo"], rr["hi"], color=BLUE, linewidth=1.6, zorder=2)
            ax.plot(rr["att"], yy, "o", color=BLUE, markersize=5.5, zorder=3)
            ax.text(xtxt, yy, f"+{mnum(rr['att'])} ({mnum(rr['lo'])}, {mnum(rr['hi'])})",
                    fontsize=7.3, color=INK, ha="left", va="center", family="Arial")
    ax.set_yticks(ys)
    ax.set_yticklabels([t for t, _ in ylabels], fontsize=7.8, color=INK)
    for t, (_, is_head) in zip(ax.get_yticklabels(), ylabels):
        if is_head:
            t.set_fontweight("bold"); t.set_fontsize(8.6)
    ax.set_xticks([-4, 0, 4, 8, 12, 16])
    ax.set_xticklabels([str(v).replace("-", MINUS) for v in [-4, 0, 4, 8, 12, 16]])
    ax.set_xlabel("ATT, percentage points", fontsize=9, color=INK)
    ax.text(xtxt, n + 0.05, "ATT (95% CI)", fontsize=7.6, color=SUB, ha="left",
            va="bottom")
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(BASEC)
    ax.tick_params(colors=SUB, labelsize=8, left=False)
    for l in ax.get_xticklabels():
        l.set_color(INK)
    fig.tight_layout(pad=0.5)
    save(fig, "figS2_subgroup_forest")
    print("  final figures complete")


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="USM staggered DiD pipeline")
    ap.add_argument("--raw", default="data/raw", help="directory with YRBS + USDA raw files")
    ap.add_argument("--work", default="data/work", help="scratch directory (extracted MDBs)")
    ap.add_argument("--out", default="output", help="output directory (panels, tables, figures)")
    ap.add_argument("--check", action="store_true", help="only verify that raw files exist")
    ap.add_argument("--stages", default="1,2,3,4,5,6",
                    help="comma list: 1=USDA 2=YRBS build 3=first stage "
                         "4=second stage 5=extended analyses 6=final figures")
    args = ap.parse_args()
    raw, work, out = Path(args.raw), Path(args.work), Path(args.out)
    work.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)

    required = (["sadc_2017_state_a_m.dat", "sadc_2017_state_n_z.dat",
                 "2017_sadc_states_a-m_sas_input_program.sas",
                 "sadc_2019_state_a_m.dat", "sadc_2019_state_n_z.dat",
                 "2019 SADC States A-M SAS Input Program.sas"]
                + DAT_SPEC[2025]["files"] + [DAT_SPEC[2025]["sas"]]
                + list(sorted({MDB_SPEC[2021]["pattern"], MDB_SPEC[2023]["pattern"]}))
                + ["01slfypart-11.xlsx", "08sbfypart-11.xlsx"])
    missing = [f for f in required if not (raw / f.replace("*", "")).exists()
               and not list(raw.glob(f))]
    if missing:
        print("Missing raw files:")
        for f in missing:
            print("  -", f)
        print("YRBS SADC files: https://www.cdc.gov/yrbs/dstr/index.html")
        if args.check:
            sys.exit(1)

    stages = {int(s) for s in args.stages.split(",")}
    usda = None
    if 1 in stages:
        print("[Stage 1] USDA participation panel")
        usda = build_usda_panel(raw, out, work)
    if 2 in stages:
        print("[Stage 2] YRBS individual-level panel")
        panel = build_yrbs_panel(raw, work, out)
        agg = aggregate_states(panel, out)
        print(f"  aggregates: {len(agg)} state-x-cycle cells")
    if 3 in stages:
        if usda is None:
            usda = pd.read_csv(out / "usda_state_adp_2019_2025.csv")
        first_stage(usda, out)
    if 4 in stages:
        agg = pd.read_parquet(out / "state_cycle_aggregates.parquet")
        second_stage(agg, out)
    if 5 in stages:
        panel = pd.read_parquet(out / "yrbs_panel.parquet")
        extended_analyses(panel, raw, work, out)
    if 6 in stages:
        if usda is None:
            usda = pd.read_csv(out / "usda_state_adp_2019_2025.csv")
        make_figures(usda, out)
    print("Pipeline complete.")


if __name__ == "__main__":
    main()
