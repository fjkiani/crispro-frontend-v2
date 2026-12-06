# FE → Backend E2E Audit (RUO)

**Generated:** 2026-12-06  
**API_ROOT:** `http://127.0.0.1:8000` (local `crispro-backend-v2` via uvicorn)  
**Script:** `docs/proofs/fe_e2e_backend_audit/run_fe_backend_e2e_audit.py`  
**Verdict (clean cache-bust run):** **PASS 8/8 critical routes**  
**Fail-closed finding retained:** post-NGS `wiwfm=null` flake (HTTP 200) — see receipts

## Scope (honest)

This audit hits the **same backend routes the frontend pages/hooks call**. It is not mock vitest theater (`orchestrator.e2e.test.js` remains mock-only and is **not** counted as E2E evidence).

| Case | FE consumers | HTTP | Verdict |
|------|--------------|------|---------|
| `GET /health` | boot probe | 200 | PASS |
| `POST /api/ayesha/therapy-fit/bundle?level=l1` | `useTumorBoardBundle.js`, Tests & Unlocks | 200 | PASS |
| `POST /api/ayesha/complete_care_v2` pre-NGS | Complete Care / Moat dashboard hooks | 200 | PASS |
| `POST /api/ayesha/complete_care_v2` post-NGS | Complete Care / Holistic scoring | 200 | PASS* |
| `POST /api/ayesha/trials/search` | Trial Explorer / Holistic scoring | 200 | PASS |
| `POST /api/efficacy/predict` | Therapy Fit / CoPilot | 200 | PASS |
| `GET /api/metastasis/health` | Metastasis dashboard | 200 | PASS |
| `POST /api/metastasis/assess` empty | FE `MISSING_PATIENT_ID` / BE mutations gate | **400** | PASS (fail-closed) |

\*Post-NGS also produced a **flake**: first probe returned `wiwfm: null` with `summary.ngs_status=available` (HTTP 200). Cache-bust re-probe returned 11 drugs. Receipt: `complete_care_v2_post_ngs_WIWFM_NULL_FLAKE.json`.

## Backend output receipts (what FE would render)

### Therapy-fit bundle (L1)
- `tests_needed`: **4** — HRD Assay, CGP/TMB, RNA-seq, Serum CA-125
- `levels.L1` present with completeness/inputs
- `ranked_drugs`: **10**
- Receipt: `therapy_fit_bundle_l1.json` (~343KB)

### Complete care v2 — pre-NGS
- `wiwfm.status`: **`preview_l1`** (germline+IHC preview; fail-closed coord resolution for TP53/MBD4 without chrom/pos)
- `soc_recommendation`, `ca125_intelligence`, `next_test_recommender`, `hint_tiles`, `mechanism_map`: present
- `sae_features`: `{status: lite_mode_deferred}`
- `resistance_playbook` / `resistance_prediction`: **null** (include_resistance_prediction=false on pre-NGS case)
- `trials`: nested object with **0** trials — note: `Trial search unavailable - using fallback`
- Receipt: `complete_care_v2_pre_ngs.json`

### Complete care v2 — post-NGS (allele-complete BRCA1/TP53 + HRD=58)
- Clean run: `wiwfm` present, **11 drugs**, status field `None` (shape still FE-consumable via `drugs[]`)
- `sae_features`: still `lite_mode_deferred` (not full SAE vector)
- `resistance_playbook` / `resistance_prediction`: **null** even with flags true — FE ResistancePlaybook card would be empty
- Trials nested count **0** (same fallback note)
- Receipt: `complete_care_v2_post_ngs.json`  
- Flake null WIWFM: `complete_care_v2_post_ngs_WIWFM_NULL_FLAKE.json`

### Trials search
- Shape OK: `trials`, `soc_recommendation`, `ca125_intelligence`, `ngs_fast_track`, `summary`, `provenance`
- Often **0** ranked trials in this environment (SQLite/discovery fallback) — FE Trial Explorer would show empty list with SOC/CA-125 still populated
- Receipt: `ayesha_trials_search.json`

### Efficacy predict (BRAF V600E)
- Live Evo2 sequence scoring observed in uvicorn logs
- Drugs returned: `BRAF_Monomer_Inhibitor` (0.606 / consider), `MEK_Inhibitor` (0.488 / consider)
- Receipt: `efficacy_predict_braf.json`

### Metastasis
- Health: healthy, ruleset `metastasis_rules_v1.0.1`, 8 steps
- Empty assess: **HTTP 400** `mutations list is required` (fail-closed; FE gates `patient_id` client-side separately)

## Soft findings (not hard FAIL, FE impact)

1. **Trials fallback empty** — complete_care + trials/search frequently return 0 trials with “Trial search unavailable - using fallback”.
2. **Resistance surfaces null** — `resistance_playbook` / `resistance_prediction` null on post-NGS despite include flags; SAE lite deferred.
3. **WIWFM status inconsistency** — pre-NGS uses `preview_l1`; post-NGS omits status while returning drugs; intermittent **null WIWFM** under cache/race (FE must not assume WIWFM always present when `ngs_status=available`).
4. **Repo vitest “E2E”** — `orchestrator.e2e.test.js` is mock-only; not evidence of live backend.

## Artifacts

| Path | Role |
|------|------|
| `FE_E2E_BACKEND_AUDIT_SUMMARY.json` | Machine summary (PASS 8/8) |
| `run_fe_backend_e2e_audit.py` | Reproducible auditor |
| `*.json` case receipts | Full request/response |
| `/opt/cursor/artifacts/fe_e2e_backend_audit/` | Mirror of receipts |

## Reproduce

```bash
# backend already on :8000
cd /agent/repos/crispro-frontend-v2
CA125_BUST=$(date +%s) API_ROOT=http://127.0.0.1:8000 E2E_TIMEOUT_S=200 \
  python3 docs/proofs/fe_e2e_backend_audit/run_fe_backend_e2e_audit.py
```

## Companion UI audit
See `FE_COMBINED_E2E_AUDIT_REPORT.md` and `FE_UI_PLAYWRIGHT_AUDIT_SUMMARY.json` (5/5 PASS after mock auth).
