#!/usr/bin/env python3
"""
HealthGuide: Bulk FHIR NDJSON Data Extraction
Extracts diabetic kidney disease risk parameters from SMART Bulk FHIR NDJSON files.
"""

import csv
import json
import logging
import os
import sys
from collections import defaultdict
from datetime import datetime, date, timezone
from pathlib import Path

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------

BASE_DIR = Path(__file__).resolve().parent
BULK_DIR = Path(os.environ.get(
    "BULK_FHIR_DIR",
    str(BASE_DIR / "bulk-data-client" / "sample-bulk-fhir-datasets-1000-patients"),
))
OUTPUT_CSV = Path(os.environ.get("OUTPUT_CSV", str(BASE_DIR / "bulk_diabetic_patients.csv")))
REPORT_PATH = Path(os.environ.get("COMPLETENESS_REPORT", str(BASE_DIR / "bulk_data_completeness_report.txt")))

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    handlers=[logging.StreamHandler(sys.stdout)],
)
log = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Clinical code definitions (same as synthea_extract.py)
# ---------------------------------------------------------------------------

DIABETES_ICD10_PREFIXES = ["E10", "E11", "E13"]
DIABETES_SNOMED_CODES = {
    "44054006", "73211009", "422034002", "368581000119106",
    "90781000119102", "431855005", "431856006", "433144002",
    "741000119101", "46177005", "1551000119108", "1501000119109",
    "97331000119101", "60951000119105",
}
DIABETES_DISPLAY_KEYWORDS = ["type 2 diabetes", "type 1 diabetes", "diabetes mellitus"]

CV_ICD10_PREFIXES = ["I21", "I22", "I63"]
CV_SNOMED_CODES = {
    "22298006", "399211009", "230690007", "195186005", "57054005",
}
CV_DISPLAY_KEYWORDS = ["myocardial infarction", "heart attack", "stroke", "cerebrovascular"]

DR_SNOMED_CODES = {
    "422034002", "1551000119108", "1501000119109", "97331000119101",
    "60951000119105", "4855003", "390834004", "59276001",
}
DR_DISPLAY_KEYWORDS = ["diabetic retinopathy", "macular edema and retinopathy", "blindness due to type 2 diabetes"]

LOINC_HBA1C = {"4548-4"}
LOINC_EGFR = {"33914-3", "77147-7"}
LOINC_CREATININE = {"2160-0"}
LOINC_UACR = {"9318-7", "14959-1"}
LOINC_BP_PANEL = {"85354-9", "55284-4"}
LOINC_SYSTOLIC = {"8480-6"}
LOINC_DIASTOLIC = {"8462-4"}

LOINC_ALL_OBS = {
    "eGFR": {"33914-3", "77147-7"},
    "Serum Creatinine": {"2160-0"},
    "UACR": {"9318-7", "14959-1"},
    "Urine Albumin": {"14957-5"},
    "Urine Creatinine": {"2161-8"},
    "HbA1c": {"4548-4"},
    "Total Cholesterol": {"2093-3"},
    "LDL Cholesterol": {"13457-7", "18262-6"},
    "HDL Cholesterol": {"2085-9"},
    "Triglycerides": {"2571-8"},
    "Hemoglobin": {"718-7"},
    "Serum Albumin": {"1751-7"},
    "Cystatin-C": {"33863-2"},
    "Systolic BP": {"8480-6"},
    "Diastolic BP": {"8462-4"},
    "BMI": {"39156-5"},
    "Smoking Status": {"72166-2"},
}

ACEI_ARB_TERMS = [
    "lisinopril", "enalapril", "ramipril", "captopril", "benazepril",
    "fosinopril", "quinapril", "perindopril", "trandolapril", "moexipril",
    "losartan", "valsartan", "irbesartan", "candesartan", "telmisartan",
    "olmesartan", "azilsartan", "eprosartan",
]
SGLT2I_TERMS = [
    "empagliflozin", "dapagliflozin", "canagliflozin", "ertugliflozin",
    "sotagliflozin", "jardiance", "farxiga", "invokana",
]
GLP1_TERMS = [
    "semaglutide", "liraglutide", "dulaglutide", "exenatide",
    "lixisenatide", "tirzepatide",
]
STATIN_TERMS = [
    "atorvastatin", "rosuvastatin", "simvastatin", "pravastatin",
    "lovastatin", "fluvastatin", "pitavastatin",
]
METFORMIN_TERMS = ["metformin"]
INSULIN_TERMS = ["insulin"]

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def parse_date(date_str: str | None) -> date | None:
    if not date_str:
        return None
    try:
        return datetime.fromisoformat(date_str.replace("Z", "+00:00")).date()
    except (ValueError, TypeError):
        try:
            return date.fromisoformat(date_str[:10])
        except (ValueError, TypeError):
            return None


def years_between(d1: date, d2: date) -> float:
    return abs((d2 - d1).days) / 365.25


def get_codings(resource: dict) -> list[dict]:
    return resource.get("code", {}).get("coding", [])


def extract_patient_ref(resource: dict) -> str | None:
    """Extract patient ID from subject.reference like 'Patient/uuid'."""
    ref = resource.get("subject", {}).get("reference", "")
    if ref.startswith("Patient/"):
        return ref.split("/", 1)[1]
    # Also check urn:uuid: format
    if ref.startswith("urn:uuid:"):
        return ref[len("urn:uuid:"):]
    return ref if ref else None


def egfr_from_creatinine(creatinine: float, age: float, is_female: bool) -> float:
    """CKD-EPI 2021 equation (race-free)."""
    if is_female:
        k, alpha = 0.7, -0.241
        ratio = creatinine / k
        return 142 * (min(ratio, 1.0) ** alpha if ratio <= 1.0 else ratio ** -1.200) * (0.9938 ** age) * 1.012
    else:
        k, alpha = 0.9, -0.302
        ratio = creatinine / k
        return 142 * (min(ratio, 1.0) ** alpha if ratio <= 1.0 else ratio ** -1.200) * (0.9938 ** age)


# ---------------------------------------------------------------------------
# NDJSON reader
# ---------------------------------------------------------------------------


def read_ndjson_files(directory: Path, prefix: str) -> list[dict]:
    """Read all NDJSON files matching a prefix (e.g., 'Observation')."""
    records = []
    files = sorted(directory.glob(f"{prefix}.*.ndjson"))
    for fp in files:
        log.info(f"  Reading {fp.name}...")
        with open(fp) as f:
            for line in f:
                line = line.strip()
                if line:
                    try:
                        records.append(json.loads(line))
                    except json.JSONDecodeError:
                        pass
    log.info(f"  -> {len(records)} {prefix} records from {len(files)} file(s)")
    return records


# ---------------------------------------------------------------------------
# Phase 1: Load and index all data by patient
# ---------------------------------------------------------------------------


def load_all_data(directory: Path) -> dict:
    """Load all NDJSON files and index resources by patient ID."""

    log.info("Loading Patient records...")
    patients_raw = read_ndjson_files(directory, "Patient")
    patients = {p["id"]: p for p in patients_raw if p.get("id")}
    log.info(f"Total patients: {len(patients)}")

    log.info("Loading Condition records...")
    conditions_raw = read_ndjson_files(directory, "Condition")
    conditions_by_patient: dict[str, list] = defaultdict(list)
    for c in conditions_raw:
        pid = extract_patient_ref(c)
        if pid:
            conditions_by_patient[pid].append(c)
    log.info(f"Conditions indexed for {len(conditions_by_patient)} patients")

    log.info("Loading Observation records...")
    observations_raw = read_ndjson_files(directory, "Observation")
    observations_by_patient: dict[str, list] = defaultdict(list)
    for o in observations_raw:
        pid = extract_patient_ref(o)
        if pid:
            observations_by_patient[pid].append(o)
    log.info(f"Observations indexed for {len(observations_by_patient)} patients")

    log.info("Loading MedicationRequest records...")
    medrequests_raw = read_ndjson_files(directory, "MedicationRequest")
    meds_by_patient: dict[str, list] = defaultdict(list)
    for m in medrequests_raw:
        pid = extract_patient_ref(m)
        if pid:
            meds_by_patient[pid].append(m)
    log.info(f"MedicationRequests indexed for {len(meds_by_patient)} patients")

    return {
        "patients": patients,
        "conditions": conditions_by_patient,
        "observations": observations_by_patient,
        "med_requests": meds_by_patient,
    }


# ---------------------------------------------------------------------------
# Phase 2: Identify diabetic patients
# ---------------------------------------------------------------------------


def is_diabetic(conditions: list[dict]) -> bool:
    for cond in conditions:
        for coding in get_codings(cond):
            code = coding.get("code", "")
            if any(code.startswith(p) for p in DIABETES_ICD10_PREFIXES):
                return True
            if code in DIABETES_SNOMED_CODES:
                return True
        # Check display text
        text = cond.get("code", {}).get("text", "").lower()
        for coding in get_codings(cond):
            text += " " + coding.get("display", "").lower()
        if any(kw in text for kw in DIABETES_DISPLAY_KEYWORDS):
            return True
    return False


# ---------------------------------------------------------------------------
# Phase 3: Extract clinical parameters
# ---------------------------------------------------------------------------


def diabetes_onset_date(conditions: list[dict]) -> date | None:
    earliest = None
    for cond in conditions:
        is_dm = False
        for coding in get_codings(cond):
            code = coding.get("code", "")
            if any(code.startswith(p) for p in DIABETES_ICD10_PREFIXES):
                is_dm = True
            if code in DIABETES_SNOMED_CODES:
                is_dm = True
        if not is_dm:
            text = cond.get("code", {}).get("text", "").lower()
            for coding in get_codings(cond):
                text += " " + coding.get("display", "").lower()
            if any(kw in text for kw in DIABETES_DISPLAY_KEYWORDS):
                is_dm = True
        if not is_dm:
            continue
        onset = parse_date(cond.get("onsetDateTime"))
        if not onset:
            onset = parse_date(cond.get("onsetPeriod", {}).get("start"))
        if not onset:
            onset = parse_date(cond.get("recordedDate"))
        if onset and (earliest is None or onset < earliest):
            earliest = onset
    return earliest


def has_condition(conditions: list[dict], snomed_codes: set, icd_prefixes: list, display_keywords: list) -> bool:
    for cond in conditions:
        for coding in get_codings(cond):
            code = coding.get("code", "")
            if any(code.startswith(p) for p in icd_prefixes):
                return True
            if code in snomed_codes:
                return True
        text = cond.get("code", {}).get("text", "").lower()
        for coding in get_codings(cond):
            text += " " + coding.get("display", "").lower()
        if any(kw in text for kw in display_keywords):
            return True
    return False


def effective_date(obs: dict) -> date | None:
    for field in ["effectiveDateTime", "effectiveInstant"]:
        d = parse_date(obs.get(field))
        if d:
            return d
    period = obs.get("effectivePeriod", {})
    return parse_date(period.get("start"))


def get_obs_value(obs: dict) -> float | None:
    vq = obs.get("valueQuantity")
    if vq and vq.get("value") is not None:
        return float(vq["value"])
    return None


def get_bp_components(obs: dict) -> tuple[float | None, float | None]:
    systolic, diastolic = None, None
    for comp in obs.get("component", []):
        for coding in comp.get("code", {}).get("coding", []):
            code = coding.get("code", "")
            if code in LOINC_SYSTOLIC:
                vq = comp.get("valueQuantity", {})
                if vq.get("value") is not None:
                    systolic = float(vq["value"])
            elif code in LOINC_DIASTOLIC:
                vq = comp.get("valueQuantity", {})
                if vq.get("value") is not None:
                    diastolic = float(vq["value"])
    return systolic, diastolic


def most_recent_obs(observations: list[dict], loinc_codes: set) -> dict | None:
    best, best_date = None, None
    for obs in observations:
        for coding in get_codings(obs):
            if coding.get("code", "") in loinc_codes:
                d = effective_date(obs)
                if d and (best_date is None or d > best_date):
                    best = obs
                    best_date = d
                break
    return best


def most_recent_bp(observations: list[dict]) -> tuple[float | None, float | None]:
    best_date = None
    systolic, diastolic = None, None
    for obs in observations:
        for coding in get_codings(obs):
            if coding.get("code", "") in LOINC_BP_PANEL:
                d = effective_date(obs)
                if d and (best_date is None or d > best_date):
                    s, dia = get_bp_components(obs)
                    if s is not None:
                        systolic, diastolic, best_date = s, dia, d
                break
    # Fallback: standalone systolic/diastolic
    if systolic is None:
        obs = most_recent_obs(observations, LOINC_SYSTOLIC)
        if obs:
            systolic = get_obs_value(obs)
    if diastolic is None:
        obs = most_recent_obs(observations, LOINC_DIASTOLIC)
        if obs:
            diastolic = get_obs_value(obs)
    return systolic, diastolic


def check_medications(med_requests: list[dict], drug_terms: list[str]) -> bool:
    for mr in med_requests:
        concept = mr.get("medicationCodeableConcept", {})
        text = concept.get("text", "").lower()
        for c in concept.get("coding", []):
            text += " " + c.get("display", "").lower()
        for term in drug_terms:
            if term in text:
                return True
    return False


def extract_patient_row(
    patient: dict,
    conditions: list[dict],
    observations: list[dict],
    med_requests: list[dict],
) -> dict:
    today = date.today()
    patient_id = patient.get("id", "unknown")
    gender = patient.get("gender", "").lower()
    is_female = gender == "female"

    birth = parse_date(patient.get("birthDate"))
    age = years_between(birth, today) if birth else None

    onset = diabetes_onset_date(conditions)
    dm_duration = years_between(onset, today) if onset else None

    hba1c_obs = most_recent_obs(observations, LOINC_HBA1C)
    hba1c = get_obs_value(hba1c_obs) if hba1c_obs else None

    egfr_obs = most_recent_obs(observations, LOINC_EGFR)
    egfr = get_obs_value(egfr_obs) if egfr_obs else None
    if egfr is None and age is not None:
        creat_obs = most_recent_obs(observations, LOINC_CREATININE)
        creat_val = get_obs_value(creat_obs) if creat_obs else None
        if creat_val and creat_val > 0:
            egfr = round(egfr_from_creatinine(creat_val, age, is_female), 1)

    uacr_obs = most_recent_obs(observations, LOINC_UACR)
    uacr = get_obs_value(uacr_obs) if uacr_obs else None

    systolic, diastolic = most_recent_bp(observations)

    on_acei_arb = check_medications(med_requests, ACEI_ARB_TERMS)
    on_sglt2i = check_medications(med_requests, SGLT2I_TERMS)
    cv_event = has_condition(conditions, CV_SNOMED_CODES, CV_ICD10_PREFIXES, CV_DISPLAY_KEYWORDS)
    dr = has_condition(conditions, DR_SNOMED_CODES, [], DR_DISPLAY_KEYWORDS)

    return {
        "patient_id": patient_id,
        "age": round(age, 1) if age is not None else "",
        "diabetes_duration_years": round(dm_duration, 1) if dm_duration is not None else "",
        "hba1c": round(hba1c, 1) if hba1c is not None else "",
        "egfr": round(egfr, 1) if egfr is not None else "",
        "uacr": round(uacr, 1) if uacr is not None else "",
        "systolic_bp": round(systolic, 0) if systolic is not None else "",
        "diastolic_bp": round(diastolic, 0) if diastolic is not None else "",
        "on_acei_arb": "yes" if on_acei_arb else "no",
        "on_sglt2i": "yes" if on_sglt2i else "no",
        "prior_cv_event": "yes" if cv_event else "no",
        "diabetic_retinopathy": "yes" if dr else "no",
    }


# ---------------------------------------------------------------------------
# Completeness tracking
# ---------------------------------------------------------------------------


def track_completeness(
    patient: dict,
    conditions: list[dict],
    observations: list[dict],
    med_requests: list[dict],
    tracker: dict,
) -> None:
    tracker["total"] += 1

    if patient.get("birthDate"):
        tracker["demographics"]["Age (birthDate)"] += 1
    if patient.get("gender"):
        tracker["demographics"]["Sex (gender)"] += 1
    for ext in patient.get("extension", []):
        url = ext.get("url", "")
        if "us-core-race" in url:
            tracker["demographics"]["Race"] += 1
        elif "us-core-ethnicity" in url:
            tracker["demographics"]["Ethnicity"] += 1

    found_codes: set[str] = set()
    for obs in observations:
        for coding in get_codings(obs):
            found_codes.add(coding.get("code", ""))

    for var_name, loinc_set in LOINC_ALL_OBS.items():
        if found_codes & loinc_set:
            tracker["observations"][var_name] += 1

    # BP from panels
    has_sbp_panel, has_dbp_panel = False, False
    for obs in observations:
        if has_sbp_panel and has_dbp_panel:
            break
        for coding in get_codings(obs):
            if coding.get("code") in LOINC_BP_PANEL:
                s, d = get_bp_components(obs)
                if s is not None:
                    has_sbp_panel = True
                if d is not None:
                    has_dbp_panel = True
                break
    if has_sbp_panel and not (found_codes & LOINC_SYSTOLIC):
        tracker["observations"]["Systolic BP"] += 1
    if has_dbp_panel and not (found_codes & LOINC_DIASTOLIC):
        tracker["observations"]["Diastolic BP"] += 1

    if diabetes_onset_date(conditions):
        tracker["observations"]["Diabetes Onset Date"] = tracker["observations"].get("Diabetes Onset Date", 0) + 1

    med_classes = {
        "ACE-i or ARB": ACEI_ARB_TERMS,
        "SGLT2 inhibitor": SGLT2I_TERMS,
        "GLP-1 agonist": GLP1_TERMS,
        "Statin": STATIN_TERMS,
        "Metformin": METFORMIN_TERMS,
        "Insulin": INSULIN_TERMS,
    }
    for cls_name, terms in med_classes.items():
        if check_medications(med_requests, terms):
            tracker["medications"][cls_name] += 1

    if has_condition(conditions, CV_SNOMED_CODES, CV_ICD10_PREFIXES, CV_DISPLAY_KEYWORDS):
        tracker["cv_event"] += 1
    if has_condition(conditions, DR_SNOMED_CODES, [], DR_DISPLAY_KEYWORDS):
        tracker["diabetic_retinopathy"] += 1


# ---------------------------------------------------------------------------
# Report generation
# ---------------------------------------------------------------------------


def generate_report(tracker: dict, csv_rows: list[dict], total_patients: int) -> str:
    total = tracker["total"]
    now = datetime.now(tz=timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC")
    sep = "=" * 80

    lines = [
        sep,
        "HEALTHGUIDE DATA COMPLETENESS AUDIT",
        "SMART Bulk FHIR Dataset (1000-patient sample)",
        f"Generated: {now}",
        sep, "",
        "SUMMARY",
        "-" * 7,
        f"Total Patients in Dataset: {total_patients}",
        f"Diabetic Patients Found: {total}",
        f"Patients Exported to CSV: {len(csv_rows)}",
        f"Diabetic Retinopathy: {tracker.get('diabetic_retinopathy', 0)}",
        f"Prior CV Events: {tracker.get('cv_event', 0)}",
        "",
    ]

    def tbl_hdr():
        return f"| {'Variable':<25} | {'Patients with Data':>18} | {'% Available':>11} | {'Notes':<20} |"

    def tbl_div():
        return f"|{'-' * 27}|{'-' * 20}|{'-' * 13}|{'-' * 22}|"

    def tbl_row(label, count, note=""):
        pct = round(count / total * 100, 1) if total else 0
        return f"| {label:<25} | {count:>6} / {total:<9} | {pct:>10}% | {note:<20} |"

    lines += ["", sep, "VARIABLE AVAILABILITY", sep, "", "DEMOGRAPHICS:", tbl_hdr(), tbl_div()]
    for var, count in tracker["demographics"].items():
        lines.append(tbl_row(var, count))

    categories = {
        "KIDNEY FUNCTION": ["eGFR", "Serum Creatinine", "UACR", "Urine Albumin", "Urine Creatinine", "Serum Albumin", "Cystatin-C"],
        "GLYCEMIC CONTROL": ["HbA1c"],
        "CARDIOVASCULAR": ["Systolic BP", "Diastolic BP", "Total Cholesterol", "LDL Cholesterol", "HDL Cholesterol", "Triglycerides"],
        "HEMATOLOGY": ["Hemoglobin"],
        "OTHER": ["BMI", "Smoking Status", "Diabetes Onset Date"],
    }
    for cat_name, var_names in categories.items():
        lines += ["", f"{cat_name}:", tbl_hdr(), tbl_div()]
        for vn in var_names:
            count = tracker["observations"].get(vn, 0)
            loinc_note = ""
            if vn in LOINC_ALL_OBS:
                loinc_note = f"LOINC {','.join(sorted(LOINC_ALL_OBS[vn]))}"
            elif vn == "Diabetes Onset Date":
                loinc_note = "Condition.onset"
            lines.append(tbl_row(vn, count, loinc_note[:20]))

    lines += ["", sep, "MEDICATION COVERAGE", sep, ""]
    lines.append(f"| {'Medication Class':<25} | {'Patients on Med':>18} | {'% Coverage':>11} |")
    lines.append(f"|{'-' * 27}|{'-' * 20}|{'-' * 13}|")
    for cls_name, count in tracker["medications"].items():
        pct = round(count / total * 100, 1) if total else 0
        lines.append(f"| {cls_name:<25} | {count:>6} / {total:<9} | {pct:>10}% |")

    lines += ["", sep, "RISK MODEL FEASIBILITY", sep, ""]
    lines.append("Based on data availability, can we run these validated models?")
    lines.append("")

    models = {
        "KFRE 4-variable": {
            "required": "Age, Sex, eGFR, UACR",
            "check": lambda r: r["age"] != "" and r["egfr"] != "" and r["uacr"] != "",
        },
        "UKPDS Risk Engine": {
            "required": "Age, DM Duration, Sex, HbA1c, SBP, Total Chol, HDL",
            "check": lambda r: r["age"] != "" and r["diabetes_duration_years"] != "" and r["hba1c"] != "" and r["systolic_bp"] != "",
        },
        "ASCVD Risk Calculator": {
            "required": "Age, Sex, Race, Total Chol, HDL, SBP, Smoking",
            "check": lambda r: r["age"] != "" and r["systolic_bp"] != "",
        },
        "Simple DKD Risk Score": {
            "required": "Age, eGFR (or Creatinine), HbA1c, BP",
            "check": lambda r: r["age"] != "" and r["egfr"] != "" and r["hba1c"] != "" and r["systolic_bp"] != "",
        },
    }
    for model_name, info in models.items():
        count = sum(1 for r in csv_rows if info["check"](r))
        pct = round(count / len(csv_rows) * 100, 1) if csv_rows else 0
        feasibility = "HIGH" if pct >= 70 else ("MEDIUM" if pct >= 40 else "LOW")
        lines.append(f"{model_name}")
        lines.append(f"  Required: {info['required']}")
        lines.append(f"  Patients with ALL required: {count} / {len(csv_rows)} ({pct}%)")
        lines.append(f"  Feasibility: {feasibility}")
        lines.append("")

    lines += [sep, "RECOMMENDATIONS", sep, ""]
    lines.append("Based on data availability:")
    lines.append("")

    csv_total = len(csv_rows) if csv_rows else 1
    egfr_pct = sum(1 for r in csv_rows if r["egfr"] != "") / csv_total * 100
    uacr_pct = sum(1 for r in csv_rows if r["uacr"] != "") / csv_total * 100
    hba1c_pct = sum(1 for r in csv_rows if r["hba1c"] != "") / csv_total * 100
    bp_pct = sum(1 for r in csv_rows if r["systolic_bp"] != "") / csv_total * 100

    rec = 1
    if egfr_pct >= 70 and uacr_pct >= 70:
        lines.append(f"{rec}. IMPLEMENT KFRE: eGFR ({egfr_pct:.0f}%) and UACR ({uacr_pct:.0f}%) availability support reliable kidney risk scoring.")
        rec += 1
    elif egfr_pct >= 50:
        lines.append(f"{rec}. CONDITIONAL KFRE: eGFR available ({egfr_pct:.0f}%) but UACR limited ({uacr_pct:.0f}%). Flag 'order UACR' for missing patients.")
        rec += 1

    if hba1c_pct >= 70 and bp_pct >= 70:
        lines.append(f"{rec}. IMPLEMENT Simple DKD Score: HbA1c ({hba1c_pct:.0f}%) and BP ({bp_pct:.0f}%) broadly available.")
        rec += 1

    lines.append(f"{rec}. Use CKD-EPI equation to calculate eGFR from serum creatinine when direct eGFR is missing.")
    rec += 1
    lines.append(f"{rec}. Calculate UACR from Urine Albumin + Urine Creatinine when direct UACR is absent.")
    rec += 1

    gap_vars = []
    for vn, loincs in LOINC_ALL_OBS.items():
        count = tracker["observations"].get(vn, 0)
        pct = round(count / total * 100, 1) if total else 0
        if pct < 50:
            gap_vars.append((vn, pct))
    gap_vars.sort(key=lambda x: x[1])
    if gap_vars:
        gap_list = ", ".join(f"{n} ({p}%)" for n, p in gap_vars[:7])
        lines.append(f"{rec}. DATA GAPS to flag as 'order this test' alerts: {gap_list}")

    lines += ["", sep, "END OF REPORT", sep]
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main():
    log.info(f"Processing Bulk FHIR NDJSON from {BULK_DIR}...")

    data = load_all_data(BULK_DIR)
    patients = data["patients"]
    conditions = data["conditions"]
    observations = data["observations"]
    med_requests = data["med_requests"]

    # Identify diabetic patients
    diabetic_ids = []
    for pid in patients:
        if is_diabetic(conditions.get(pid, [])):
            diabetic_ids.append(pid)

    log.info(f"Diabetic patients: {len(diabetic_ids)} / {len(patients)}")

    # Extract and track
    csv_rows: list[dict] = []
    tracker = {
        "total": 0,
        "demographics": {"Age (birthDate)": 0, "Sex (gender)": 0, "Race": 0, "Ethnicity": 0},
        "observations": {vn: 0 for vn in LOINC_ALL_OBS},
        "medications": {
            "ACE-i or ARB": 0, "SGLT2 inhibitor": 0, "GLP-1 agonist": 0,
            "Statin": 0, "Metformin": 0, "Insulin": 0,
        },
        "cv_event": 0,
        "diabetic_retinopathy": 0,
    }

    for idx, pid in enumerate(diabetic_ids, 1):
        if idx % 50 == 0:
            log.info(f"Extracting patient {idx}/{len(diabetic_ids)}...")

        patient = patients[pid]
        conds = conditions.get(pid, [])
        obs = observations.get(pid, [])
        meds = med_requests.get(pid, [])

        track_completeness(patient, conds, obs, meds, tracker)
        row = extract_patient_row(patient, conds, obs, meds)
        csv_rows.append(row)

    log.info(f"Extraction complete: {len(csv_rows)} rows.")

    # Write CSV
    if csv_rows:
        fieldnames = [
            "patient_id", "age", "diabetes_duration_years", "hba1c", "egfr",
            "uacr", "systolic_bp", "diastolic_bp", "on_acei_arb", "on_sglt2i",
            "prior_cv_event", "diabetic_retinopathy",
        ]
        with open(OUTPUT_CSV, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(csv_rows)
        log.info(f"CSV written to {OUTPUT_CSV} ({len(csv_rows)} rows)")

    report = generate_report(tracker, csv_rows, len(patients))
    REPORT_PATH.write_text(report)
    log.info(f"Report written to {REPORT_PATH}")

    print("\n" + report)


if __name__ == "__main__":
    main()
