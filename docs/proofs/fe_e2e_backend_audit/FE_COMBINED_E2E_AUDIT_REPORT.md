# FE→Backend E2E Audit Report (fail-closed)

Generated: 2026-12-06T13:04:59.239166+00:00

## Verdict
- Live API auditor: **PASS** (8/8) — critical_failed=[]
- Playwright UI auditor: **PASS** (5/5) — critical_failed=[]
- Auth wall without mock auth is **FAIL** (`BLOCKED_AUTH`). Local E2E uses `VITE_ENABLE_MOCK_AUTH=true` + Mars `ak@ak.com` session seed.

## Soft findings (documented, not hard FAIL)
- `SOFT:AUTH_401_COUNT:3`
- `SOFT:TRIALS_EMPTY`
- `SOFT:WIWFM_NULL_OR_ABSENT`

## Live API case table
- `health`: PASS HTTP 200
- `therapy_fit_bundle_l1`: PASS HTTP 200
- `complete_care_v2_pre_ngs`: PASS HTTP 200
- `complete_care_v2_post_ngs`: PASS HTTP 200
- `ayesha_trials_search`: PASS HTTP 200
- `efficacy_predict_braf`: PASS HTTP 200
- `metastasis_health`: PASS HTTP 200
- `metastasis_assess_missing_patient`: PASS HTTP 400

## Post-NGS WIWFM receipt
- HTTP 200; drugs_len=11 (cache-bust path). Prior flake retained: `complete_care_v2_post_ngs_WIWFM_NULL_FLAKE.json`.

## UI case table
- `ayesha_complete_care`: PASS matched=['SOC', 'Complete Care', 'Carboplatin', 'Next Test', 'Research Use'] findings=['SOFT:AUTH_401_COUNT:3', 'SOFT:WIWFM_NULL_OR_ABSENT', 'SOFT:TRIALS_EMPTY']
- `ayesha_tests`: PASS matched=['Tests', 'Unlock', 'HRD', 'RUO'] findings=['SOFT:AUTH_401_COUNT:3']
- `ayesha_therapy_fit`: PASS matched=['Therapy', 'Fit'] findings=['SOFT:AUTH_401_COUNT:3']
- `ayesha_trials`: PASS matched=['Trial', 'CA-125'] findings=['SOFT:AUTH_401_COUNT:3', 'SOFT:WIWFM_NULL_OR_ABSENT', 'SOFT:TRIALS_EMPTY']
- `ayesha_holistic_scoring`: PASS matched=['Holistic', 'Mechanism', 'Trial', 'MoA', 'vector'] findings=['SOFT:AUTH_401_COUNT:3']

## Artifacts
- Screenshots + video under `docs/proofs/fe_e2e_backend_audit/` and `/opt/cursor/artifacts/fe_e2e_backend_audit/`
- Video: `{'path': '/opt/cursor/artifacts/fe_e2e_backend_audit/fe_ui_e2e_demo.webm', 'sha256': '08f1e71e3bad0760ac849409dbf41d1fc712daa702b4d6891624fe893c3eee95', 'bytes': 5126195}`
- Scripts: `run_fe_backend_e2e_audit.py`, `run_fe_ui_playwright_audit.mjs`

## Honest gaps
- Default Complete Care UI profile: WIWFM null + trials empty (pre-NGS / search fallback) — soft.
- Mock session → `/api/auth/profile` + `/api/agents` 401 — soft, care APIs still 200.
- Resistance playbook/prediction often null on default profile — soft.
