# HealthGuide: Epic FHIR Data Completeness Audit

## 1. PROBLEM

We are building a diabetes complications risk prediction tool called **HealthGuide**. Before we can implement any validated clinical risk models (like KFRE for kidney failure or UKPDS for cardiovascular risk), we need to understand what patient data is actually available in EHR systems.

**The challenge:** Clinical risk models require specific variables (eGFR, UACR, HbA1c, diabetes duration, etc.), but we don't know what percentage of diabetic patients actually have these data points recorded. If key variables are missing 50-60% of the time, the models won't work reliably.

**We need a data completeness audit before writing any risk scoring logic.**

---

## 2. OUR APPROACH

Query Epic's FHIR sandbox to:

1. Find 100 patients with a diabetes diagnosis
2. For each patient, check which clinical variables are present
3. Generate a completeness report showing what % of patients have each required data point
4. This will tell us which validated risk models are actually feasible given real-world data availability

---

## 3. EPIC SANDBOX ACCESS DETAILS

### Authentication Method
Backend Services (JWT Bearer) - OAuth 2.0 Client Credentials Flow

### Endpoints

| Endpoint | URL |
|----------|-----|
| **Token URL** | `https://fhir.epic.com/interconnect-fhir-oauth/oauth2/token` |
| **FHIR Base URL** | `https://fhir.epic.com/interconnect-fhir-oauth/api/FHIR/R4` |

### Credentials

| Item | Value |
|------|-------|
| **Client ID (Production)** | `ae75ad90-f8b1-4dfc-a642-5a18cd57b3ae` |
| **Non-Production Client ID** | `d6fda640-cbec-4bbb-8e5f-ab0c52914297` |
| **JWK Set URL** | `https://gist.githubusercontent.com/qashsolutions/a28188f4593744e51cad2ff101d86fdb/raw/d79c20c921c5b4895e513a79f3866b` |
| **Key ID (kid)** | `healthguide-key-1` |
| **Algorithm** | `RS384` |

### Private Key

The private key is in the file `private_key.pem` (provided separately). It looks like:

```
-----BEGIN PRIVATE KEY-----
MIIEvgIBADANBgkqhkiG9w0BAQEFAASC...
[base64 encoded content]
-----END PRIVATE KEY-----
```

**IMPORTANT:** Keep this key secret. Never commit to git or share publicly.

### Authentication Flow

```
Step 1: Generate JWT
-----------------------
Header:
{
  "alg": "RS384",
  "typ": "JWT",
  "kid": "healthguide-key-1"
}

Payload:
{
  "iss": "d6fda640-cbec-4bbb-8e5f-ab0c52914297",  // Non-Production Client ID
  "sub": "d6fda640-cbec-4bbb-8e5f-ab0c52914297",  // Same as iss
  "aud": "https://fhir.epic.com/interconnect-fhir-oauth/oauth2/token",
  "jti": "<unique-uuid>",
  "exp": <now + 5 minutes>,
  "iat": <now>,
  "nbf": <now>
}

Sign with RS384 using private_key.pem


Step 2: Request Access Token
-----------------------------
POST https://fhir.epic.com/interconnect-fhir-oauth/oauth2/token
Content-Type: application/x-www-form-urlencoded

grant_type=client_credentials
&client_assertion_type=urn:ietf:params:oauth:client-assertion-type:jwt-bearer
&client_assertion=<signed-jwt-from-step-1>


Step 3: Use Access Token
-------------------------
GET https://fhir.epic.com/interconnect-fhir-oauth/api/FHIR/R4/Patient
Authorization: Bearer <access_token>
Accept: application/fhir+json
```

### FHIR APIs Available

| Resource | Operations |
|----------|------------|
| Patient | Read, Search |
| Observation (Labs) | Read, Search |
| Condition (Diagnoses) | Read, Search |
| MedicationRequest | Read, Search |
| Medication | Read, Search |

---

## 4. WHAT TO CHECK FOR EACH DIABETIC PATIENT

### Step 1: Find Diabetic Patients

Search Condition resource for diabetes diagnoses:

**ICD-10 Codes:**
- `E11.*` - Type 2 diabetes mellitus
- `E10.*` - Type 1 diabetes mellitus  
- `E13.*` - Other specified diabetes mellitus

**SNOMED Code:**
- `73211009` - Diabetes mellitus

**FHIR Query Example:**
```
GET /Condition?code=E11&_count=100
```

Or search for patients and filter by condition.

### Step 2: For Each Patient, Check These Variables

#### Demographics (from Patient resource)

| Variable | FHIR Path | Required By |
|----------|-----------|-------------|
| Age | `Patient.birthDate` | All models |
| Sex | `Patient.gender` | All models |
| Race/Ethnicity | `Patient.extension` (us-core-race, us-core-ethnicity) | UKPDS, ASCVD |

#### Laboratory Results (from Observation resource)

| Variable | LOINC Code | Required By |
|----------|------------|-------------|
| eGFR | `33914-3` | KFRE |
| Serum Creatinine | `2160-0` | Calculate eGFR if eGFR missing |
| UACR (urine albumin/creatinine ratio) | `9318-7` | KFRE |
| Urine Albumin | `14957-5` | Alternative to UACR |
| Urine Creatinine | `2161-8` | Calculate UACR if needed |
| HbA1c | `4548-4` | UKPDS, general |
| Total Cholesterol | `2093-3` | UKPDS, ASCVD |
| LDL Cholesterol | `13457-7` | ASCVD |
| HDL Cholesterol | `2085-9` | UKPDS, ASCVD |
| Triglycerides | `2571-8` | General |
| Hemoglobin | `718-7` | DKD models |
| Serum Albumin | `1751-7` | DKD models |
| Cystatin-C | `33863-2` | Advanced DKD |

#### Vital Signs (from Observation resource)

| Variable | LOINC Code | Required By |
|----------|------------|-------------|
| Systolic Blood Pressure | `8480-6` | UKPDS, ASCVD |
| Diastolic Blood Pressure | `8462-4` | General |
| BMI | `39156-5` | General |
| Body Weight | `29463-7` | General |
| Body Height | `8302-2` | Calculate BMI |

#### Social History (from Observation resource)

| Variable | LOINC Code | Required By |
|----------|------------|-------------|
| Smoking Status | `72166-2` | UKPDS, ASCVD |

#### Condition Details

| Variable | FHIR Path | Required By |
|----------|-----------|-------------|
| Diabetes Onset Date | `Condition.onsetDateTime` | UKPDS (for duration calculation) |
| Comorbidities (HTN, CHF, etc.) | `Condition.code` | Risk stratification |

### Step 3: Medication Check

For each patient, check `MedicationRequest` for active prescriptions in these classes:

| Medication Class | Why It Matters | Example Drugs |
|------------------|----------------|---------------|
| ACE inhibitors | Renal/CV protection | lisinopril, enalapril, ramipril |
| ARBs | Renal/CV protection | losartan, valsartan, irbesartan |
| SGLT2 inhibitors | Renal/CV protection | empagliflozin, dapagliflozin, canagliflozin |
| GLP-1 receptor agonists | CV protection | semaglutide, liraglutide, dulaglutide |
| Statins | CV protection | atorvastatin, rosuvastatin, simvastatin |
| Metformin | First-line diabetes | metformin |
| Insulin | Diabetes control | various |

Search by generic drug name in `MedicationRequest.medicationCodeableConcept` or referenced `Medication` resource.

---

## 5. OUTPUT FORMAT

Generate a report saved as `data_completeness_report.txt` with this structure:

```
================================================================================
HEALTHGUIDE DATA COMPLETENESS AUDIT
Epic FHIR Sandbox
Generated: [timestamp]
================================================================================

SUMMARY
-------
Total Diabetic Patients Found: [X]
Successfully Analyzed: [X]
Data Date Range: [earliest observation] to [latest observation]

================================================================================
VARIABLE AVAILABILITY
================================================================================

DEMOGRAPHICS:
| Variable              | Patients with Data | % Available | Notes          |
|-----------------------|-------------------|-------------|----------------|
| Age (birthDate)       | X / 100           | X%          |                |
| Sex (gender)          | X / 100           | X%          |                |
| Race                  | X / 100           | X%          |                |
| Ethnicity             | X / 100           | X%          |                |

KIDNEY FUNCTION:
| Variable              | Patients with Data | % Available | Notes          |
|-----------------------|-------------------|-------------|----------------|
| eGFR                  | X / 100           | X%          | LOINC 33914-3  |
| Serum Creatinine      | X / 100           | X%          | LOINC 2160-0   |
| UACR                  | X / 100           | X%          | LOINC 9318-7   |
| Urine Albumin         | X / 100           | X%          | LOINC 14957-5  |
| Cystatin-C            | X / 100           | X%          | LOINC 33863-2  |
| Serum Albumin         | X / 100           | X%          | LOINC 1751-7   |

GLYCEMIC CONTROL:
| Variable              | Patients with Data | % Available | Notes          |
|-----------------------|-------------------|-------------|----------------|
| HbA1c                 | X / 100           | X%          | LOINC 4548-4   |

CARDIOVASCULAR:
| Variable              | Patients with Data | % Available | Notes          |
|-----------------------|-------------------|-------------|----------------|
| Systolic BP           | X / 100           | X%          | LOINC 8480-6   |
| Diastolic BP          | X / 100           | X%          | LOINC 8462-4   |
| Total Cholesterol     | X / 100           | X%          | LOINC 2093-3   |
| LDL Cholesterol       | X / 100           | X%          | LOINC 13457-7  |
| HDL Cholesterol       | X / 100           | X%          | LOINC 2085-9   |
| Triglycerides         | X / 100           | X%          | LOINC 2571-8   |

HEMATOLOGY:
| Variable              | Patients with Data | % Available | Notes          |
|-----------------------|-------------------|-------------|----------------|
| Hemoglobin            | X / 100           | X%          | LOINC 718-7    |

OTHER:
| Variable              | Patients with Data | % Available | Notes          |
|-----------------------|-------------------|-------------|----------------|
| BMI                   | X / 100           | X%          | LOINC 39156-5  |
| Smoking Status        | X / 100           | X%          | LOINC 72166-2  |
| Diabetes Onset Date   | X / 100           | X%          | Condition.onset|

================================================================================
MEDICATION COVERAGE
================================================================================

| Medication Class      | Patients on Med   | % Coverage  |
|-----------------------|-------------------|-------------|
| ACE-i or ARB          | X / 100           | X%          |
| SGLT2 inhibitor       | X / 100           | X%          |
| GLP-1 agonist         | X / 100           | X%          |
| Statin                | X / 100           | X%          |
| Metformin             | X / 100           | X%          |
| Insulin (any)         | X / 100           | X%          |

================================================================================
RISK MODEL FEASIBILITY
================================================================================

Based on data availability, can we run these validated models?

KFRE (Kidney Failure Risk Equation) - 4 variable version
  Required: Age, Sex, eGFR, UACR
  Patients with ALL required: X / 100 (X%)
  Feasibility: [HIGH/MEDIUM/LOW]

KFRE (Kidney Failure Risk Equation) - 8 variable version  
  Required: Age, Sex, eGFR, UACR, Calcium, Phosphate, Albumin, Bicarbonate
  Patients with ALL required: X / 100 (X%)
  Feasibility: [HIGH/MEDIUM/LOW]

UKPDS Risk Engine (Cardiovascular)
  Required: Age, Diabetes Duration, Sex, HbA1c, SBP, Total Chol, HDL
  Patients with ALL required: X / 100 (X%)
  Feasibility: [HIGH/MEDIUM/LOW]

ASCVD Risk Calculator
  Required: Age, Sex, Race, Total Chol, HDL, SBP, BP Treatment, Diabetes, Smoking
  Patients with ALL required: X / 100 (X%)
  Feasibility: [HIGH/MEDIUM/LOW]

Simple DKD Risk Score (fallback)
  Required: Age, eGFR (or Creatinine), HbA1c, BP
  Patients with ALL required: X / 100 (X%)
  Feasibility: [HIGH/MEDIUM/LOW]

================================================================================
RECOMMENDATIONS
================================================================================

Based on data availability:

1. [Which models can we reliably implement?]

2. [What data gaps should trigger "order this test" alerts?]

3. [What fallback approach should we use when data is missing?]

================================================================================
RAW DATA (for further analysis)
================================================================================

[Optional: Include JSON or CSV of per-patient data availability matrix]

================================================================================
END OF REPORT
================================================================================
```

---

## 6. DEPENDENCIES

```bash
pip install pyjwt requests cryptography
```

---

## 7. FILE STRUCTURE

```
healthguide-audit/
├── private_key.pem          # Your private key (DO NOT COMMIT)
├── epic_audit.py            # Main script
├── data_completeness_report.txt  # Output report
└── raw_patient_data.json    # Optional: raw data for analysis
```

---

## 8. IMPORTANT NOTES

1. **Rate Limiting:** Epic may rate limit requests. Add delays between API calls if needed.

2. **Sandbox Data:** Epic's sandbox has synthetic/test patients, not real patient data. Results show data structure availability, not real-world clinical completeness.

3. **Error Handling:** Some patients may not have certain resource types. Handle 404s gracefully.

4. **Pagination:** If more than 100 results, FHIR uses `Bundle.link` for pagination.

5. **Date Filtering:** For Observations, consider filtering to recent data (e.g., last 2 years) using `date=ge2023-01-01`.

---

## 9. SUCCESS CRITERIA

The script is successful if it:

- [ ] Authenticates with Epic using JWT
- [ ] Finds diabetic patients
- [ ] Queries each data type for each patient
- [ ] Generates the completeness report
- [ ] Identifies which risk models are feasible

---

## 10. NEXT STEPS AFTER AUDIT

Once we have the completeness report:

1. **If UACR available >70%:** Implement KFRE as primary kidney risk model
2. **If UACR available <50%:** Use simpler model OR flag "UACR not ordered" as clinical gap
3. **If diabetes duration missing:** Calculate from earliest HbA1c or diabetes Condition date
4. **Design fallback logic** for missing variables based on actual availability

---

*End of Prompt*
