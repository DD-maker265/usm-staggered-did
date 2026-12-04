# Universal Free School Meals × Adolescent Diet — Reproducible Pipeline

One-file pipeline covering the full analysis of state **universal free school
meal (USM)** policies and **adolescent dietary behaviors**:

data acquisition → cleaning/harmonization → Callaway–Sant'Anna staggered
difference-in-differences estimation (first stage + second stage) →
robustness checks → extended analyses (subgroups, BMI, placebo, Nevada
de-implementation module) → final figures.

## Study design

- **Exposure**: state policies continuing universal free school meals after the
  federal nationwide waiver expired (June 2022).
  - Cohort g = 2023 (SY2022–23 laws): CA, VT, ME
  - Cohort g = 2025 (SY2023–24 laws): MI, NM, MA
  - NV = de-implementation case (state-funded SY2022–23 only, lapsed),
    analyzed separately and excluded from the main panel
- **First stage**: USDA/FNS state average daily participation (ADP) in NSLP and
  SBP, FY2019–2025, outcome ln(ADP)
- **Second stage**: YRBS state-level dietary outcomes (soda, fruit, vegetable,
  breakfast behaviors), survey cycles 2017–2025
- **Estimator**: Callaway & Sant'Anna (2021) group-time ATT — doubly robust,
  not-yet-treated controls, universal base period, state-equal-weighted
  aggregate panel (Python package [`differences`](https://github.com/dhuritz/differences))

## Requirements

- Python 3.12+
- One CDC file parsed with fixed-width positions per the SAS input programs;
  Microsoft Access (.mdb) files are read with `access_parser` (no MS Office needed)

```bash
pip install -r requirements.txt
```

## Data (all public, not included in this repository)

Download the following into one directory (e.g. `data/raw/`):

1. **YRBS State and Local Youth Risk Behavior Surveys (SADC)**, CDC
   <https://www.cdc.gov/yrbs/dstr/index.html>
   - ASCII state files, 2017 / 2019 / 2025 releases (`.dat`, split A–M / N–Z;
     2025 split a–d / e–h / m / n–p / q–t / u–z) + the SAS input program for
     each release
   - Access databases, 2021 / 2023 releases (`.zip` containing `.MDB`)
2. **USDA FNS Child Nutrition Tables** (state-level FY participation)
   <https://www.fns.usda.gov/pd/child-nutrition-tables>
   - `01slfypart-11.xlsx` (NSLP) and `08sbfypart-11.xlsx` (SBP), current
     editions covering FY2021 onward — the script downloads these directly
     from the FNS CDN if absent
   - Archived FY2019–2023 editions (via the Wayback Machine), renamed to
     `01slfypart_old.xlsx` and `08sbfypart_old.pdf` (SBP archived edition is
     a PDF table; parsed with `pypdf`)

Two documented data hazards are handled inside the pipeline:

- each SADC state file is a **cumulative pool** of the site's full history
  (1991– ), so every record is filtered by its own `YEAR` field and, for each
  (state × true survey year), the **earliest file release** is retained
  (late-releasing years, e.g. VT-2017 appearing in the "2019" file, are
  recovered this way);
- the `.dat` releases carry CDC **derived** binary items (1/2) whereas the
  2021/2023 MDB releases carry **raw** 1–7 frequency items, so outcome
  derivations follow the release layout (details in the module docstring).

Verify that all raw files are in place:

```bash
python usm_did_pipeline.py --raw data/raw --check
```

## Usage

```bash
python usm_did_pipeline.py --raw data/raw --work data/work --out output
```

- `--work` is scratch space (extracted MDBs); `--out` receives all outputs
- `--stages` runs a subset, e.g. `--stages 3,4,5,6` (default `1,2,3,4,5,6`):
  1. USDA participation panel
  2. YRBS individual-level panel + state × cycle aggregates
  3. First stage (full + clean event studies)
  4. Second stage (8 outcomes + drop-2021 / never-treated robustness)
  5. Extended analyses (subgroups, BMI, placebo, Nevada)
  6. Final figures (TIFF + PDF, 600 dpi)

## Outputs (`--out`)

| File(s) | Content |
|---|---|
| `usda_state_adp_2019_2025.csv`, `yrbs_panel.parquet`, `state_cycle_aggregates.parquet` | harmonized panels |
| `usda_first_stage_summary.csv`, `usda_{NSLP,SBP}[_clean]_{group_time,event_time}.csv` | first-stage ATTs, event studies, pre-trend Wald tests |
| `cs_{outcome}_{group_time,event_time}.csv`, `second_stage_overall.csv` | second-stage results (main) |
| `subgroup_results.csv`, `subgroup_cells.csv`, `bmi_results.csv`, `placebo_seatbelt_group_time.csv`, `nv_exploratory.csv` | extended analyses |
| `fig1_participation_diet`, `fig2_main_events`, `figS1_analysis_pipeline`, `figS2_subgroup_forest` (`.tiff` + `.pdf`) | final figures |
