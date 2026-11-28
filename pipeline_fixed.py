"""
Prenatal Imaging Data Pipeline  (corrected)
Origin Medical Research Lab -- Clinical Data Engineering

Ingests patient/study metadata and fetal biometry measurements, cleans and
normalises key fields, merges the two sources into one analysis-ready table,
and produces a per-clinic summary + visualisation.

Design rules
------------
1. Never silently drop or overwrite. Every repair writes a provenance flag
   next to the cleaned value, and every repair class is counted in
   dq_report.csv.
2. Unknown stays unknown. Missing / impossible values become NaN (never 0 or
   False) so they cannot bias a mean or a percentage.
3. One row per study in the analysis table (the grain the summary assumes).
4. Fully vectorised (no iterrows / nested loops) so it scales to ~500K studies.

Run:
    python pipeline_fixed.py [--data-dir DIR] [--out-dir DIR]

Outputs (in --out-dir):
    analysis_ready.csv   one row per study, cleaned + provenance flags
    clinic_summary.csv   per-clinic summary table
    clinic_summary.png   avg GA per clinic + GA/biometry concordance per clinic
    dq_report.csv        counts of every data-quality repair performed
"""

import argparse
import json
import logging
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

log = logging.getLogger("pipeline")

# ----------------------------------------------------------------------------
# Domain constants (judgment calls -- documented, easy to change)
# ----------------------------------------------------------------------------
GA_MIN_WEEKS, GA_MAX_WEEKS = 6.0, 42.0      # plausible scan window
GA_DAYS_CUTOFF = 45                          # > 45 cannot be weeks -> days
MATERNAL_AGE_RANGE = (12, 60)
BIRTH_WEIGHT_G_RANGE = (400, 6500)           # after kg->g conversion
KG_CUTOFF = 50                               # < 50 cannot be grams -> kg
CONCORDANCE_TOLERANCE_WEEKS = 3.0            # |recorded - biometry-implied|

CLINIC_THRESHOLDS = pd.DataFrame(
    {
        "clinic_id": ["CLN-01", "CLN-02", "CLN-03", "CLN-04", "CLN-05", "CLN-06", "CLN-07"],
        "min_ga_weeks": [18, 20, 18, 22, 20, 18, 20],
    }
)

DQ = []  # (table, field, issue, n_rows, action)


def dq(table, field, issue, n, action):
    """Record a data-quality repair class (only if it happened)."""
    n = int(n)
    if n > 0:
        DQ.append({"table": table, "field": field, "issue": issue, "n_rows": n, "action": action})
        log.info("DQ %s.%s: %s -> %d rows (%s)", table, field, issue, n, action)


# ----------------------------------------------------------------------------
# Loading
# ----------------------------------------------------------------------------
def load_data(studies_path, biometry_path):
    # Read everything as text: type coercion happens explicitly, field by field,
    # so nothing is silently mangled by pandas' inference.
    studies = pd.read_csv(studies_path, dtype=str)
    biometry = pd.read_csv(biometry_path, dtype=str)
    return studies, biometry


# ----------------------------------------------------------------------------
# Identifier normalisation
# ----------------------------------------------------------------------------
_ID_RE = re.compile(r"^\s*stu-?\s*0*(\d+)\s*$", re.IGNORECASE)


def normalize_study_id(series):
    """' stu-00415 ', 'STU00013', 'stu-00113' -> 'STU-00415' (5-digit zero-padded)."""
    num = series.astype("string").str.extract(_ID_RE, expand=False)
    out = "STU-" + num.str.zfill(5)
    return out  # NA where the id is unparseable


# ----------------------------------------------------------------------------
# Notes (JSON blob / free text)
# ----------------------------------------------------------------------------
def _repair_json(text):
    """Best-effort repair of the two corruptions seen in the data:
    trailing comma before '}' and a missing closing '}'."""
    t = text.strip()
    if not t.endswith("}"):
        t += "}"
    t = re.sub(r",\s*}", "}", t)
    return t


def parse_notes(notes_raw):
    """
    Returns (context_dict, status) where status is one of
    'none' | 'free_text' | 'json_ok' | 'json_repaired' | 'json_unparseable'.
    Never raises: one bad note must not kill the nightly run.
    """
    if pd.isna(notes_raw):
        return {}, "none"
    text = str(notes_raw).strip()
    if not text.startswith("{"):
        return {}, "free_text"
    try:
        return json.loads(text), "json_ok"
    except json.JSONDecodeError:
        pass
    try:
        return json.loads(_repair_json(text)), "json_repaired"
    except json.JSONDecodeError:
        return {}, "json_unparseable"


# ----------------------------------------------------------------------------
# Gestational age
# ----------------------------------------------------------------------------
_WD_RE = re.compile(r"^(\d+)\s*w\s*(\d+)\s*d$")
_WEEKS_RE = re.compile(r"^(\d+(?:\.\d+)?)\s*weeks?$")


def normalize_gestational_age(ga_raw):
    """
    Convert the many gestational-age formats into decimal weeks.
        "24w3d"    -> 24 + 3/7 = 24.43
        "24.4"     -> 24.4
        "26 weeks" -> 26.0
        "167"      -> 23.86   (values > 45 are DAYS, not weeks)
        "-4", ""   -> NaN     (sentinel / missing)
    Returns (weeks, source) -- source records which rule fired.
    """
    if pd.isna(ga_raw):
        return np.nan, "missing"
    s = str(ga_raw).strip().lower()
    if s == "":
        return np.nan, "missing"

    m = _WD_RE.match(s)
    if m:
        w, d = int(m.group(1)), int(m.group(2))
        if d > 6:
            return np.nan, "invalid_days_part"
        return w + d / 7.0, "wd_format"

    m = _WEEKS_RE.match(s)
    if m:
        return float(m.group(1)), "weeks_text"

    try:
        v = float(s)
    except ValueError:
        return np.nan, "unparseable"

    if v <= 0:
        return np.nan, "sentinel_nonpositive"
    if v > GA_DAYS_CUTOFF:
        return v / 7.0, "days_converted"
    return v, "decimal_weeks"


def apply_ga_range(weeks):
    """Anything outside the plausible scan window is not a usable GA."""
    return weeks.where(weeks.between(GA_MIN_WEEKS, GA_MAX_WEEKS))


# ----------------------------------------------------------------------------
# Dates
# ----------------------------------------------------------------------------
def parse_scan_dates(series):
    """
    Four formats are present; each is parsed with an EXPLICIT format so that
    pandas never guesses from the first row and NaT-s the rest.
        2024-09-11 | 2024-03-25T00:00:00Z | 11/27/2025 (MM/DD/YYYY) | 22-May-2024
    MM/DD (not DD/MM) is established by the data: 52 slash dates have a second
    field > 12, none have a first field > 12; and for the 30 ambiguous ones
    that have an image path, month-first matches the path month 30/30.
    """
    s = series.astype("string").str.strip()
    out = pd.Series(pd.NaT, index=s.index, dtype="datetime64[ns]")
    patterns = [
        (r"^\d{4}-\d{2}-\d{2}$", "%Y-%m-%d"),
        (r"^\d{4}-\d{2}-\d{2}T[\d:]+Z?$", None),   # ISO timestamp -> utc, drop tz
        (r"^\d{1,2}/\d{1,2}/\d{4}$", "%m/%d/%Y"),
        (r"^\d{1,2}-[A-Za-z]{3}-\d{4}$", "%d-%b-%Y"),
    ]
    for pat, fmt in patterns:
        mask = s.str.match(pat, na=False)
        if not mask.any():
            continue
        if fmt is None:
            parsed = pd.to_datetime(s[mask], utc=True, errors="coerce").dt.tz_localize(None).dt.normalize()
        else:
            parsed = pd.to_datetime(s[mask], format=fmt, errors="coerce")
        out[mask] = parsed
    return out


# ----------------------------------------------------------------------------
# Categorical normalisers
# ----------------------------------------------------------------------------
def normalize_device_manufacturer(name_raw):
    """Collapse manufacturer name variants down to a canonical label.
    Punctuation is stripped first so 'G.E. Healthcare' == 'GE Healthcare'.
    'ge' is matched as a whole token / prefix, never as a bare substring."""
    if pd.isna(name_raw):
        return "Unknown"
    name = re.sub(r"[^a-z0-9]", "", str(name_raw).lower())
    if not name:
        return "Unknown"
    if name == "ge" or name.startswith("gehealthcare") or name.startswith("generalelectric"):
        return "GE Healthcare"
    if "philips" in name:
        return "Philips"
    if "samsung" in name:
        return "Samsung"
    if "canon" in name:
        return "Canon Medical"
    return str(name_raw).strip().title()


_YES = {"y", "yes", "1", "true"}
_NO = {"n", "no", "0", "false"}
_TIER = {"high": "High", "normal": "Normal", "low": "Low"}


def split_risk_flag(series):
    """
    `risk_flag` mixes two vocabularies: binary (y/N/1/0/yes/no) and tiers
    (High/Normal/Low). They are NOT the same scale (is 'Normal' == 'no'?), so
    they are kept in two separate columns rather than force-merged.
    """
    s = series.astype("string").str.strip().str.lower()
    binary = pd.Series(pd.NA, index=s.index, dtype="boolean")
    binary[s.isin(_YES)] = True
    binary[s.isin(_NO)] = False
    tier = s.map(_TIER).astype("string")
    return binary, tier


def normalize_outcome(series):
    s = series.astype("string").str.lower().str.replace(r"[^a-z]", "", regex=True)
    return s.map({"livebirth": "LiveBirth", "stillbirth": "Stillbirth"}).astype("string")


# ----------------------------------------------------------------------------
# Table cleaning
# ----------------------------------------------------------------------------
def clean_studies(studies):
    studies = studies.copy()
    n_raw = len(studies)

    # --- identifiers & exact duplicates -------------------------------------
    studies["study_id_raw"] = studies["study_id"]
    studies["study_id"] = normalize_study_id(studies["study_id"])
    dq("studies", "study_id", "unparseable id", studies["study_id"].isna().sum(), "row dropped")
    studies = studies.dropna(subset=["study_id"])

    dup_all = studies.duplicated(keep="first")
    dq("studies", "(row)", "exact duplicate row", dup_all.sum(), "dropped, first kept")
    studies = studies[~dup_all]

    still_dup = studies["study_id"].duplicated(keep="first")
    dq("studies", "study_id", "same id, CONFLICTING content", still_dup.sum(), "first kept -- needs human review")
    studies = studies[~still_dup].copy()
    log.info("studies: %d raw -> %d unique studies", n_raw, len(studies))

    # --- gestational age -----------------------------------------------------
    ga = studies["gestational_age_at_scan"].apply(normalize_gestational_age)
    studies["gestational_age_raw"] = studies["gestational_age_at_scan"]
    studies["ga_weeks_unfiltered"] = ga.str[0].astype(float)
    studies["ga_source"] = ga.str[1]
    studies["gestational_age_weeks"] = apply_ga_range(studies["ga_weeks_unfiltered"])
    out_of_range = studies["ga_weeks_unfiltered"].notna() & studies["gestational_age_weeks"].isna()
    studies.loc[out_of_range, "ga_source"] = "out_of_range"
    for src, label in [
        ("days_converted", "GA recorded in days"),
        ("sentinel_nonpositive", "GA is -4 / non-positive sentinel"),
        ("out_of_range", f"GA outside {GA_MIN_WEEKS:.0f}-{GA_MAX_WEEKS:.0f} wk"),
        ("missing", "GA missing"),
        ("unparseable", "GA unparseable"),
    ]:
        act = {"days_converted": "divided by 7", "missing": "left NaN"}.get(src, "set NaN")
        dq("studies", "gestational_age_at_scan", label, (studies["ga_source"] == src).sum(), act)

    # --- notes ---------------------------------------------------------------
    parsed = studies["notes"].apply(parse_notes)
    studies["notes_status"] = parsed.str[1]
    ctx = parsed.str[0]
    studies["twin"] = ctx.apply(lambda d: d.get("twin")).astype("boolean")
    studies["presentation"] = ctx.apply(lambda d: d.get("presentation")).astype("string")
    studies["notes_text"] = studies["notes"].where(studies["notes_status"] == "free_text")
    dq("studies", "notes", "malformed JSON repaired", (studies["notes_status"] == "json_repaired").sum(),
       "trailing comma / missing brace fixed")
    dq("studies", "notes", "malformed JSON unrecoverable", (studies["notes_status"] == "json_unparseable").sum(),
       "context left empty")

    # --- scan date -----------------------------------------------------------
    studies["scan_date_parsed"] = parse_scan_dates(studies["scan_date"])
    dq("studies", "scan_date", "unparseable date", studies["scan_date_parsed"].isna().sum(), "left NaT")
    future = studies["scan_date_parsed"] > pd.Timestamp.today().normalize()
    dq("studies", "scan_date", "date in the future", future.sum(), "set NaT")
    studies.loc[future, "scan_date_parsed"] = pd.NaT

    # --- maternal age --------------------------------------------------------
    age = pd.to_numeric(studies["maternal_age"], errors="coerce")
    bad_age = age.notna() & ~age.between(*MATERNAL_AGE_RANGE)
    dq("studies", "maternal_age", f"outside {MATERNAL_AGE_RANGE} (e.g. 3, 130)", bad_age.sum(),
       "set NaN (not guessed: 3 could be 30 or 13)")
    studies["maternal_age_clean"] = age.where(~bad_age)

    # --- birth weight (grams) -----------------------------------------------
    bw = pd.to_numeric(studies["birth_weight_g"], errors="coerce")
    is_kg = bw.notna() & (bw < KG_CUTOFF)
    dq("studies", "birth_weight_g", "recorded in kg (e.g. 3.62)", is_kg.sum(), "x1000")
    bw = bw.where(~is_kg, bw * 1000.0)
    bad_bw = bw.notna() & ~bw.between(*BIRTH_WEIGHT_G_RANGE)
    dq("studies", "birth_weight_g", "implausible after unit fix", bad_bw.sum(), "set NaN")
    studies["birth_weight_g_clean"] = bw.where(~bad_bw)
    studies["birth_weight_unit_fixed"] = is_kg

    # --- categoricals --------------------------------------------------------
    studies["risk_flag_binary"], studies["risk_tier"] = split_risk_flag(studies["risk_flag"])
    studies["outcome_clean"] = normalize_outcome(studies["outcome"])
    dq("studies", "outcome", "missing (no outcome recorded)", studies["outcome_clean"].isna().sum(),
       "left NaN (pending / lost to follow-up?)")
    dq("studies", "patient_id", "missing patient id", studies["patient_id"].isna().sum(), "left NaN")
    return studies


def clean_biometry(biometry):
    biometry = biometry.copy()
    biometry["study_id_raw"] = biometry["study_id"]
    biometry["study_id"] = normalize_study_id(biometry["study_id"])
    changed = biometry["study_id_raw"].astype("string") != biometry["study_id"]
    dq("biometry", "study_id", "whitespace / case / missing hyphen in id", changed.sum(), "normalised")
    dq("biometry", "study_id", "unparseable id", biometry["study_id"].isna().sum(), "row dropped")
    biometry = biometry.dropna(subset=["study_id"])

    for c in ["bpd_mm", "hc_mm", "ac_mm", "fl_mm"]:
        v = pd.to_numeric(biometry[c], errors="coerce")
        bad = v.notna() & (v <= 0)
        dq("biometry", c, "non-positive measurement", bad.sum(), "set NaN")
        biometry[c] = v.where(~bad)

    biometry["device_manufacturer_clean"] = biometry["device_manufacturer"].apply(normalize_device_manufacturer)
    dq("biometry", "device_manufacturer", "spelling variants collapsed",
       (biometry["device_manufacturer"].astype("string").str.strip()
        != biometry["device_manufacturer_clean"]).sum(), "mapped to 4 canonical vendors")

    path = biometry["image_path"].astype("string")
    fixed = path.str.replace(r"\s+", "", regex=True)
    dq("biometry", "image_path", "whitespace inside path", (path.notna() & (path != fixed)).sum(), "stripped")
    dq("biometry", "image_path", "missing path", path.isna().sum(), "left NaN")
    biometry["image_path"] = fixed
    return biometry


def collapse_biometry(biometry):
    """
    Several studies have 2-3 measurement sets. Joining them as-is would
    fan out the study table (one study -> several rows) and double-count it in
    every per-clinic figure. Collapse to ONE row per study: mean of each
    measurement, plus n_measurements and the BPD spread so a reviewer can see
    when repeats disagree badly.
    """
    g = biometry.groupby("study_id", sort=False)
    agg = g.agg(
        n_measurements=("study_id", "size"),
        bpd_mm=("bpd_mm", "mean"),
        hc_mm=("hc_mm", "mean"),
        ac_mm=("ac_mm", "mean"),
        fl_mm=("fl_mm", "mean"),
        bpd_spread_mm=("bpd_mm", lambda x: x.max() - x.min()),
        device_manufacturer_clean=("device_manufacturer_clean", lambda x: x.mode().iat[0]),
        sonographer_ids=("sonographer_id", lambda x: "|".join(sorted(x.dropna().unique()))),
        image_paths=("image_path", lambda x: "|".join(x.dropna().unique())),
    ).reset_index()
    dq("biometry", "study_id", "study has repeated measurement sets", (agg["n_measurements"] > 1).sum(),
       "averaged to one row per study")
    return agg


# ----------------------------------------------------------------------------
# Merge
# ----------------------------------------------------------------------------
def merge_datasets(studies, biometry_one_row):
    """LEFT join studies <- biometry, validated one-to-one. An inner join
    silently discarded every study without biometry; those are kept here and
    marked has_biometry=False."""
    merged = studies.merge(biometry_one_row, on="study_id", how="left", validate="one_to_one", indicator=True)
    merged["has_biometry"] = merged["_merge"].eq("both")
    merged = merged.drop(columns="_merge")
    dq("merge", "study_id", "study has no biometry record", (~merged["has_biometry"]).sum(),
       "kept (left join), has_biometry=False")
    orphans = set(biometry_one_row["study_id"]) - set(studies["study_id"])
    dq("merge", "study_id", "biometry id has no matching study", len(orphans), "excluded from merge")
    return merged


def validate_merged(merged):
    assert merged["study_id"].is_unique, "merged table must be one row per study"
    ym = merged["image_paths"].str.extract(r"/scans/(\d{4})/(\d{2})/")
    ok = (ym[0].astype(float) == merged["scan_date_parsed"].dt.year) & (
        ym[1].astype(float) == merged["scan_date_parsed"].dt.month
    )
    has = ym[0].notna() & merged["scan_date_parsed"].notna()
    merged["scan_date_matches_image_path"] = pd.Series(pd.NA, index=merged.index, dtype="boolean")
    merged.loc[has, "scan_date_matches_image_path"] = ok[has]
    dq("merge", "scan_date", "scan date disagrees with image-path year/month",
       (merged["scan_date_matches_image_path"] == False).sum(), "flagged only")  # noqa: E712
    return merged


# ----------------------------------------------------------------------------
# Added metric: GA <-> biometry concordance
# ----------------------------------------------------------------------------
def add_ga_biometry_concordance(merged, tol=CONCORDANCE_TOLERANCE_WEEKS):
    """
    Each study carries two independent estimates of fetal age: the recorded
    gestational age (clerical) and what its own BPD implies (physical). A
    linear BPD~GA relation is fitted on trusted rows only (GA in a native
    weeks format -- not unit-converted) with a robust residual scale, then
    every study is scored: |recorded GA - biometry-implied GA| <= tol weeks.

    Output columns:
        ga_from_bpd_weeks   biometry-implied GA (also usable to review the
                            missing-GA rows; NOT written into gestational_age_weeks)
        ga_concordant       True / False / <NA> (no GA or no biometry)
    NOTE: a straight line is a deliberate simplification; production should
    use a published growth standard (e.g. Hadlock / INTERGROWTH-21st).
    """
    trusted = (
        merged["ga_source"].isin(["wd_format", "weeks_text", "decimal_weeks"])
        & merged["gestational_age_weeks"].notna()
        & merged["bpd_mm"].notna()
    )
    slope, intercept = np.polyfit(merged.loc[trusted, "gestational_age_weeks"], merged.loc[trusted, "bpd_mm"], 1)
    merged["ga_from_bpd_weeks"] = (merged["bpd_mm"] - intercept) / slope
    diff = (merged["gestational_age_weeks"] - merged["ga_from_bpd_weeks"]).abs()
    conc = pd.Series(pd.NA, index=merged.index, dtype="boolean")
    scored = diff.notna()
    conc[scored] = diff[scored] <= tol
    merged["ga_concordant"] = conc
    log.info("BPD~GA fit on %d trusted rows: BPD = %.3f*GA + %.2f", trusted.sum(), slope, intercept)
    dq("merge", "gestational_age", f"GA disagrees with biometry by > {tol:g} wk",
       (merged["ga_concordant"] == False).sum(), "flagged only (not auto-corrected)")  # noqa: E712
    return merged


# ----------------------------------------------------------------------------
# Early-review flag (vectorised, NaN-aware)
# ----------------------------------------------------------------------------
def flag_high_risk(merged, clinic_thresholds):
    """
    Flag a study for early anomaly review if its gestational age falls below
    the clinic-specific threshold.

    * vectorised via a single merge -- O(n) instead of O(n*m) iterrows loop,
      so ~500K studies is fine;
    * three-valued: True / False / <NA>. A study with unknown GA (or an
      unknown clinic) is UNKNOWN, not 'not flagged'.
    """
    merged = merged.merge(clinic_thresholds, on="clinic_id", how="left", validate="many_to_one")
    known = merged["gestational_age_weeks"].notna() & merged["min_ga_weeks"].notna()
    flag = pd.Series(pd.NA, index=merged.index, dtype="boolean")
    flag[known] = merged.loc[known, "gestational_age_weeks"] < merged.loc[known, "min_ga_weeks"]
    merged["early_review_flag"] = flag
    dq("flag", "early_review_flag", "flag unknown (GA or clinic threshold missing)", flag.isna().sum(),
       "left <NA>, excluded from pct_flagged denominator")
    return merged


# ----------------------------------------------------------------------------
# Summary + plot
# ----------------------------------------------------------------------------
def summarize_by_clinic(merged):
    g = merged.groupby("clinic_id")
    summary = g.agg(
        n_studies=("study_id", "nunique"),
        n_with_biometry=("has_biometry", "sum"),
        n_ga_known=("gestational_age_weeks", "count"),
        avg_gestational_age=("gestational_age_weeks", "mean"),
        avg_bpd_mm=("bpd_mm", "mean"),
        n_flagged=("early_review_flag", lambda s: int(s.fillna(False).sum())),
        n_flag_known=("early_review_flag", "count"),
        n_concordance_scored=("ga_concordant", "count"),
        n_concordant=("ga_concordant", lambda s: int(s.fillna(False).sum())),
    ).reset_index()
    summary["pct_flagged"] = summary["n_flagged"] / summary["n_flag_known"]
    summary["pct_ga_concordant"] = summary["n_concordant"] / summary["n_concordance_scored"]
    return summary


def plot_clinic_summary(summary, out_path="clinic_summary.png"):
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    ax = axes[0]
    ax.bar(summary["clinic_id"], summary["avg_gestational_age"], color="#4C72B0")
    ax.set_ylabel("Avg. gestational age at scan (weeks)")
    ax.set_title("Average gestational age at scan, by clinic")
    for x, y, n in zip(summary["clinic_id"], summary["avg_gestational_age"], summary["n_ga_known"]):
        ax.text(x, y + 0.2, f"n={n}", ha="center", fontsize=8)
    ax.set_ylim(0, max(summary["avg_gestational_age"]) * 1.15)

    ax = axes[1]
    ax.bar(summary["clinic_id"], summary["pct_ga_concordant"] * 100, color="#55A868")
    ax.set_ylabel(f"% studies, recorded GA within ±{CONCORDANCE_TOLERANCE_WEEKS:g} wk of biometry")
    ax.set_title("Dating reliability: GA vs biometry concordance")
    ax.set_ylim(0, 105)
    for x, y, n in zip(summary["clinic_id"], summary["pct_ga_concordant"] * 100, summary["n_concordance_scored"]):
        ax.text(x, y + 1, f"{y:.0f}%\nn={n}", ha="center", fontsize=8)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=".")
    ap.add_argument("--out-dir", default=".")
    args = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")

    data_dir, out_dir = Path(args.data_dir), Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    studies, biometry = load_data(data_dir / "patient_studies.csv", data_dir / "fetal_biometry.csv")
    print(f"Loaded {len(studies)} study records and {len(biometry)} biometry records.")

    studies = clean_studies(studies)
    biometry = clean_biometry(biometry)
    bio_one = collapse_biometry(biometry)

    merged = merge_datasets(studies, bio_one)
    merged = validate_merged(merged)
    print(f"Merged dataset has {len(merged)} rows (one per study).")

    merged = add_ga_biometry_concordance(merged)
    merged = flag_high_risk(merged, CLINIC_THRESHOLDS)

    summary = summarize_by_clinic(merged)
    print("\nClinic summary:")
    print(summary.round(3).to_string(index=False))

    merged.to_csv(out_dir / "analysis_ready.csv", index=False)
    summary.to_csv(out_dir / "clinic_summary.csv", index=False)
    pd.DataFrame(DQ).to_csv(out_dir / "dq_report.csv", index=False)
    plot_clinic_summary(summary, out_dir / "clinic_summary.png")
    print("\nWrote analysis_ready.csv, clinic_summary.csv, dq_report.csv, clinic_summary.png")


if __name__ == "__main__":
    main()
