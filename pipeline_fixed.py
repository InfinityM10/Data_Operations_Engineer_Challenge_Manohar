"""
Prenatal Imaging Data Pipeline
Origin Medical Research Lab -- Clinical Data Engineering

Ingests patient/study metadata and fetal biometry measurements, cleans and
normalises key fields, merges the two sources into one analysis-ready table,
and produces a per-clinic summary + visualisation.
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

GA_MIN_WEEKS, GA_MAX_WEEKS = 6.0, 42.0
GA_DAYS_CUTOFF = 45
MATERNAL_AGE_RANGE = (12, 60)
BIRTH_WEIGHT_G_RANGE = (400, 6500)
KG_CUTOFF = 50
CONCORDANCE_TOLERANCE_WEEKS = 3.0

CLINIC_THRESHOLDS = pd.DataFrame(
    {
        "clinic_id": ["CLN-01", "CLN-02", "CLN-03", "CLN-04", "CLN-05", "CLN-06", "CLN-07"],
        "min_ga_weeks": [18, 20, 18, 22, 20, 18, 20],
    }
)

DQ = []

def dq(table, field, issue, n, action):
    n = int(n)
    if n > 0:
        DQ.append({"table": table, "field": field, "issue": issue, "n_rows": n, "action": action})
        log.info("DQ %s.%s: %s -> %d rows (%s)", table, field, issue, n, action)

def load_data(studies_path, biometry_path):
    studies = pd.read_csv(studies_path, dtype=str)
    biometry = pd.read_csv(biometry_path, dtype=str)
    return studies, biometry

_ID_RE = re.compile(r"^\s*stu-?\s*0*(\d+)\s*$", re.IGNORECASE)

def normalize_study_id(series):
    num = series.astype("string").str.extract(_ID_RE, expand=False)
    out = "STU-" + num.str.zfill(5)
    return out

def _repair_json(text):
    t = text.strip()
    if not t.endswith("}"):
        t += "}"
    t = re.sub(r",\s*}", "}", t)
    return t

def parse_notes(notes_raw):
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

_WD_RE = re.compile(r"^(\d+)\s*w\s*(\d+)\s*d$")
_WEEKS_RE = re.compile(r"^(\d+(?:\.\d+)?)\s*weeks?$")

def normalize_gestational_age(ga_raw):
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
    return weeks.where(weeks.between(GA_MIN_WEEKS, GA_MAX_WEEKS))

def parse_scan_dates(series):
    s = series.astype("string").str.strip()
    out = pd.Series(pd.NaT, index=s.index, dtype="datetime64[ns]")
    patterns = [
        (r"^\d{4}-\d{2}-\d{2}$", "%Y-%m-%d"),
        (r"^\d{4}-\d{2}-\d{2}T[\d:]+Z?$", None),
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

def normalize_device_manufacturer(name_raw):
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
    s = series.astype("string").str.strip().str.lower()
    binary = pd.Series(pd.NA, index=s.index, dtype="boolean")
    binary[s.isin(_YES)] = True
    binary[s.isin(_NO)] = False
    tier = s.map(_TIER).astype("string")
    return binary, tier

def normalize_outcome(series):
    s = series.astype("string").str.lower().str.replace(r"[^a-z]", "", regex=True)
    return s.map({"livebirth": "LiveBirth", "stillbirth": "Stillbirth"}).astype("string")

def clean_studies(studies):
    studies = studies.copy()
    n_raw = len(studies)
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
    studies["scan_date_parsed"] = parse_scan_dates(studies["scan_date"])
    dq("studies", "scan_date", "unparseable date", studies["scan_date_parsed"].isna().sum(), "left NaT")
    future = studies["scan_date_parsed"] > pd.Timestamp.today().normalize()
    dq("studies", "scan_date", "date in the future", future.sum(), "set NaT")
    studies.loc[future, "scan_date_parsed"] = pd.NaT
    age = pd.to_numeric(studies["maternal_age"], errors="coerce")
    bad_age = age.notna() & ~age.between(*MATERNAL_AGE_RANGE)
    dq("studies", "maternal_age", f"outside {MATERNAL_AGE_RANGE} (e.g. 3, 130)", bad_age.sum(),
       "set NaN (not guessed: 3 could be 30 or 13)")
    studies["maternal_age_clean"] = age.where(~bad_age)
    bw = pd.to_numeric(studies["birth_weight_g"], errors="coerce")
    is_kg = bw.notna() & (bw < KG_CUTOFF)
    dq("studies", "birth_weight_g", "recorded in kg (e.g. 3.62)", is_kg.sum(), "x1000")
    bw = bw.where(~is_kg, bw * 1000.0)
    bad_bw = bw.notna() & ~bw.between(*BIRTH_WEIGHT_G_RANGE)
    dq("studies", "birth_weight_g", "implausible after unit fix", bad_bw.sum(), "set NaN")
    studies["birth_weight_g_clean"] = bw.where(~bad_bw)
    studies["birth_weight_unit_fixed"] = is_kg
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

def merge_datasets(studies, biometry_one_row):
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

def add_ga_biometry_concordance(merged, tol=CONCORDANCE_TOLERANCE_WEEKS):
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
# Early-review flag + clinic summary
# ----------------------------------------------------------------------------
def flag_high_risk(merged, clinic_thresholds):
    """
    Vectorised via a single merge — O(n) instead of O(n*m) iterrows loop.
    Three-valued: True / False / <NA> for unknown GA or unknown clinic.
    """
    merged = merged.merge(clinic_thresholds, on="clinic_id", how="left", validate="many_to_one")
    known = merged["gestational_age_weeks"].notna() & merged["min_ga_weeks"].notna()
    flag = pd.Series(pd.NA, index=merged.index, dtype="boolean")
    flag[known] = merged.loc[known, "gestational_age_weeks"] < merged.loc[known, "min_ga_weeks"]
    merged["early_review_flag"] = flag
    dq("flag", "early_review_flag", "flag unknown (GA or clinic threshold missing)", flag.isna().sum(),
       "left <NA>, excluded from pct_flagged denominator")
    return merged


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
    pass

def main():
    pass

if __name__ == "__main__":
    main()
