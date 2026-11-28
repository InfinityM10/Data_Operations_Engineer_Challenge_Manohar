# Prenatal Imaging Data Pipeline — Challenge Solution

**Author:** Manohar  
**Role:** Data Operations Engineer  
**Repository:** Data Operations Engineer Challenge

---

## Overview

This repository contains the solution to the Prenatal Imaging Data Pipeline challenge. The goal was to identify and fix all bugs in `pipeline_with_bugs.py` and produce a clean, fully working pipeline in `pipeline_fixed.py` that ingests two CSV datasets, cleans and normalises them, merges them into one analysis-ready table, and generates a per-clinic summary with visualisation.

The pipeline was developed step by step across 15 commits, each fixing one specific bug or problem identified in the code or the data.

---

## Repository Structure

```
├── pipeline_with_bugs.py     # Original buggy pipeline (provided)
├── pipeline_fixed.py         # Fully corrected pipeline (solution)
├── patient_studies.csv       # Raw studies dataset
├── fetal_biometry.csv        # Raw biometry measurements dataset
├── analysis_ready.csv        # Output: one row per study, cleaned + provenance flags
├── clinic_summary.csv        # Output: per-clinic summary statistics
├── clinic_summary.png        # Output: visualisation of GA and concordance by clinic
├── dq_report.csv             # Output: data quality repair counts
└── README.md
```

---

## How to Run

```bash
python pipeline_fixed.py --data-dir . --out-dir .
```

Outputs written to the same directory:
- `analysis_ready.csv`
- `clinic_summary.csv`
- `clinic_summary.png`
- `dq_report.csv`

---

## Part A — 8 Code Bugs Fixed

### C1. Crash: `parse_notes` — unhandled JSON errors
**Bug:** `json.loads()` was called directly on every note starting with `{`. 22 notes had a trailing comma or missing closing brace, causing a `JSONDecodeError` that crashed the entire run.  
**Fix:** Wrapped in a try/except chain. A `_repair_json()` helper fixes trailing commas and missing braces. If still unparseable, returns an empty dict and records the status — the pipeline never raises on a bad note.

---

### C2. Silent error: integer division on the days part of gestational age
**Bug:** `weeks + days // 7` used integer division, so `24w3d` became `24.0` instead of `24.43`. Every fractional week was silently lost.  
**Fix:** Changed to `w + d / 7.0`. Added a guard: if `d > 6` the value is invalid and returns `NaN`.

---

### C3. Silent error: no unit or range check on gestational age
**Bug:** Values like `167` (days, not weeks) and `-4` (sentinel for unknown) were passed through as weeks, producing clinic averages of 33–66 "weeks".  
**Fix:** Values `> 45` are divided by 7 (converted from days). Values `<= 0` are set to `NaN`. An `apply_ga_range()` function then clips everything outside the plausible scan window of 6–42 weeks. The conversion source is stored in `ga_source` for auditability.

---

### C4. Wrong match: manufacturer name normalisation
**Bug:** A bare `"ge" in name` substring test never matched `"G.E. Healthcare"` because the dots broke the string. This produced 5 label variants instead of 4.  
**Fix:** Punctuation is stripped first with `re.sub(r"[^a-z0-9]", "", name)`, turning `"g.e. healthcare"` into `"gehealthcare"`. GE is then matched as a whole token or known prefix, never as a loose substring.

---

### C5. Lossy join: study IDs never normalised
**Bug:** 60 biometry IDs had stray spaces, lowercase or missing hyphens (e.g. `" STU-00434"`, `"stu-00113"`, `"STU00013"`). The inner join on raw text dropped all 60 without any warning.  
**Fix:** A `normalize_study_id()` function uses a regex to extract the numeric part and rebuilds every ID as `STU-XXXXX` (5-digit zero-padded). Applied to both tables before the join.

---

### C6. Inflated counts: no deduplication, one-to-many join
**Bug:** 6 studies appeared twice (exact duplicate rows) and 8 studies had 2–3 biometry measurement sets. The join fanned out, giving 384 rows for only 370 distinct studies. The summary used `count` instead of `nunique`, double-counting duplicates.  
**Fix:** Exact duplicates are dropped. Biometry is collapsed to one row per study using `groupby().agg()` with mean measurements and a `bpd_spread_mm` column to flag disagreement. The merge uses `validate="one_to_one"` so pandas raises if the grain ever breaks again. Summary uses `nunique`.

---

### C7. Silent error: date parsing with mixed formats
**Bug:** `pd.to_datetime(..., errors="coerce")` guessed one format from the first row and silently turned all other formats into `NaT`. 187 of 384 merged rows lost their scan date.  
**Fix:** Four explicit format patterns are matched one by one with regex. Each is parsed with its own format string — nothing is guessed. Month-first (`MM/DD/YYYY`) was confirmed by cross-checking against image path months (30 of 30 ambiguous dates matched).

---

### C8. Slow and biased: `flag_high_risk`
**Bug:** A nested `for` loop using `iterrows()` was O(n × m) — fine for 450 rows but unusable at 500K. Worse, a study with unknown gestational age was reported as `False` (not flagged) rather than unknown, pulling the flagged percentage down incorrectly.  
**Fix:** Replaced with a single vectorised merge on `clinic_id`. Unknown GA stays `<NA>` (three-valued boolean). The summary denominator uses only studies where the flag is known (`n_flag_known`), keeping the percentage accurate.

---

## Part B — 14 Data Errors Fixed

### D1. Exact duplicate study rows (6 studies)
Six studies appeared twice with every column identical (e.g. STU-00001, STU-00010). Dropped using `duplicated(keep="first")`. A second pass checks for same ID with different content and logs it for human review.

---

### D2. Malformed biometry study IDs (60 rows)
IDs like `" STU-00434"`, `"STU-00415 "`, `"stu-00113"`, `"STU00013"` all failed to join. 27 still failed after trimming spaces — case and the missing hyphen also broke matching. Fixed by `normalize_study_id()` (same fix as C5). After normalising, zero orphan biometry rows remain.

---

### D3. Repeated biometry sets (8 studies)
8 studies had 2–3 measurement sets from different sonographers (e.g. STU-00105: BPD 72.0 mm and 67.4 mm). One study (STU-00227) had the same image path listed twice — likely a data entry slip. Fixed by collapsing to one row per study using mean measurements. `n_measurements` and `bpd_spread_mm` preserve the disagreement for reviewer inspection.

---

### D4. Gestational age in days, sentinel values and missing (62 + 3 + 20 rows)
- 62 values above 45 were in days (`167` → 23.86 weeks)
- 3 rows had the sentinel `-4` (meaning unknown)
- 20 rows were blank

Also mixed formats: `"24w3d"`, `"26 weeks"`, `"24.4"`, plain numbers. All handled by `normalize_gestational_age()`. Missing stays `NaN` and is never filled with zero.

---

### D5. Four scan-date formats (187 of 384 dates lost before fix)
Four formats present: ISO date, ISO timestamp, `MM/DD/YYYY` slash, `DD-Mon-YYYY`. The original single `pd.to_datetime()` call lost 187 dates silently. Fixed with explicit per-format parsing (C7). An additional cross-check compares parsed month against the `/scans/YYYY/MM/` image path — 417 matched, 0 mismatched.

---

### D6. Manufacturer name spellings (329 of 438 rows non-canonical)
14 spelling variants across 4 vendors (e.g. `"G.E. Healthcare"`, `"ge healthcare"`, `"GE"` → `"GE Healthcare"`). Fixed by C4. Unknown vendors fall through unchanged rather than being forced into a bucket.

---

### D7. Birth weight recorded in kilograms (31 studies)
Values under 50 were in kg (e.g. `3.62` → 3620 g). Fixed by multiplying by 1000 when `bw < 50`. A `birth_weight_unit_fixed` flag column is added for provenance. After the fix, the range is 1,692–4,773 g. A plausibility check then removes anything outside 400–6,500 g.

---

### D8. Impossible maternal ages (6 rows)
Three rows had `maternal_age = 3` and three had `maternal_age = 130`. Since `3` could mean 30 or 13, no guess is made — these are set to `NaN` to avoid fabricating a clinical value.

---

### D9. Two risk vocabularies mixed in one column (50 blank)
`risk_flag` contained both binary values (`y/N/1/0/yes/no`) and tier values (`High/Normal/Low`) in the same column. These are not the same scale (`Normal` ≠ `no`), so they are split into two columns: `risk_flag_binary` and `risk_tier`. The clinical team decides how to interpret them.

---

### D10. Outcome spelled six ways (115 blank)
`"Live Birth"`, `"Live birth"`, `"live_birth"`, `"LiveBirth"` → `"LiveBirth"`. `"Stillbirth"`, `"stillbirth"` → `"Stillbirth"`. Fixed by lowercasing and stripping non-letters before mapping. The 115 blank outcomes align exactly with 115 blank birth weights — left as `<NA>`, likely pending records rather than random loss.

---

### D11. Malformed JSON in notes (22 rows)
13 rows had a trailing comma before `}` and 9 rows were missing the closing `}`. Other notes were free text. Fixed by C1. Parsed context fields (`twin`, `presentation`) are flattened into real columns. Free text is kept in `notes_text`.

---

### D12. Missing patient ID (10) and missing image path (13)
10 study rows had no `patient_id` and 13 biometry rows had no `image_path`. No safe reconstruction is possible — both are left as `NaN` and counted in `dq_report.csv`. The 13 missing image paths also meant those rows could not be used in the scan date cross-check (D5).

---

### D13. Whitespace inside image paths (33 rows)
The trailing space in raw IDs like `STU-00415 ` leaked into image filenames: `/scans/2024/05/STU-00415 _03.png`. A path with a space in the filename points to a file that does not exist. Fixed by stripping all whitespace from `image_path`.

---

### D14. Studies with no biometry (47 as read, 20 after ID repair)
47 studies had no matching biometry row as written. After ID normalisation (D2), 27 were recovered and 20 genuinely had no biometry. The original inner join silently erased all 47 from the report. Changed to a left join — these 20 studies are kept with `has_biometry = False` so the clinical team can see the gap.

---

## Design Principles

1. **Never silently drop or overwrite.** Every repair writes a provenance flag and is counted in `dq_report.csv`.
2. **Unknown stays unknown.** Missing or impossible values become `NaN`, never `0` or `False`, so they cannot bias a mean or a percentage.
3. **One row per study.** The merge grain is one study row throughout, enforced by `validate="one_to_one"` and `assert merged["study_id"].is_unique`.
4. **Fully vectorised.** No `iterrows` or nested loops — scales to ~500K studies.

---

## Summary of Fixes

| # | Type | Description | Rows Affected |
|---|------|-------------|---------------|
| C1 | Code Bug | JSON notes crash | 22 notes |
| C2 | Code Bug | Integer division on days part | All `Xw Yd` values |
| C3 | Code Bug | No GA unit/range check | 62 days + 3 sentinels + 20 missing |
| C4 | Code Bug | GE manufacturer substring match | 329 of 438 rows |
| C5 | Code Bug | Study IDs not normalised before join | 60 biometry rows |
| C6 | Code Bug | No deduplication, one-to-many join | 6 duplicate studies, 8 multi-set studies |
| C7 | Code Bug | Mixed date formats not handled | 187 of 384 dates |
| C8 | Code Bug | iterrows loop, unknown GA counted as False | All flagged studies |
| D1 | Data Error | Exact duplicate study rows | 6 studies |
| D2 | Data Error | Malformed biometry IDs | 60 rows |
| D3 | Data Error | Repeated biometry sets | 8 studies |
| D4 | Data Error | GA in days, sentinel, missing | 85 rows |
| D5 | Data Error | Four scan date formats | 187 dates |
| D6 | Data Error | Manufacturer spelling variants | 329 rows |
| D7 | Data Error | Birth weight in kg | 31 studies |
| D8 | Data Error | Impossible maternal ages | 6 rows |
| D9 | Data Error | Mixed risk vocabularies | 50 blank |
| D10 | Data Error | Outcome spelled six ways | 115 blank |
| D11 | Data Error | Malformed JSON notes | 22 rows |
| D12 | Data Error | Missing patient ID / image path | 10 + 13 rows |
| D13 | Data Error | Whitespace in image paths | 33 rows |
| D14 | Data Error | Studies with no biometry | 20 studies |

> Note: D2, D3, D4, D5, D6 and D11 are the data-side face of C5, C6, C3, C7, C4 and C1 respectively. They are fixed by the same code — 16 distinct problems in total.
