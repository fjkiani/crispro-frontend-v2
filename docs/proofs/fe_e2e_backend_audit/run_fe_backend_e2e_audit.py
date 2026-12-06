#!/usr/bin/env python3
"""
FE → Backend E2E audit (RUO)

Hits the same API routes the frontend pages/hooks call, saves response receipts,
and fail-closed audits shape/keys the UI expects. No mocks. No invented vectors.

Usage:
  API_ROOT=http://127.0.0.1:8000 python3 docs/proofs/fe_e2e_backend_audit/run_fe_backend_e2e_audit.py
"""

from __future__ import annotations

import hashlib
import json
import os
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import httpx

API_ROOT = os.environ.get("API_ROOT", "http://127.0.0.1:8000").rstrip("/")
OUT_DIR = Path(__file__).resolve().parent
ARTIFACT_DIR = Path("/opt/cursor/artifacts/fe_e2e_backend_audit")
OUT_DIR.mkdir(parents=True, exist_ok=True)
ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)

TIMEOUT = float(os.environ.get("E2E_TIMEOUT_S", "180"))


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def save_receipt(name: str, payload: Any, meta: Dict[str, Any]) -> Dict[str, Any]:
    raw = json.dumps(payload, indent=2, default=str).encode("utf-8")
    path = OUT_DIR / f"{name}.json"
    path.write_bytes(raw)
    art = ARTIFACT_DIR / f"{name}.json"
    art.write_bytes(raw)
    return {
        "name": name,
        "path": str(path),
        "artifact": str(art),
        "sha256": sha256_bytes(raw),
        "bytes": len(raw),
        **meta,
    }


def call(
    client: httpx.Client,
    method: str,
    path: str,
    *,
    json_body: Optional[Dict[str, Any]] = None,
    params: Optional[Dict[str, Any]] = None,
) -> Tuple[int, Any, float, str]:
    url = f"{API_ROOT}{path}"
    t0 = time.perf_counter()
    try:
        r = client.request(method, url, json=json_body, params=params)
        elapsed = time.perf_counter() - t0
        try:
            body: Any = r.json()
        except Exception:
            body = {"_non_json": r.text[:4000]}
        return r.status_code, body, elapsed, ""
    except Exception as e:
        elapsed = time.perf_counter() - t0
        return 0, {"error": str(e)}, elapsed, str(e)


def present(d: Any, *keys: str) -> bool:
    cur = d
    for k in keys:
        if not isinstance(cur, dict) or k not in cur:
            return False
        cur = cur[k]
    return cur is not None


def audit_complete_care(body: Any) -> List[str]:
    blockers: List[str] = []
    if not isinstance(body, dict):
        return ["RESPONSE_NOT_OBJECT"]
    # OpenAPI CompleteCareV2Response required: summary, provenance
    for k in ("summary", "provenance"):
        if k not in body or body.get(k) is None:
            blockers.append(f"MISSING_REQUIRED:{k}")
    # FE AyeshaCompleteCare logs/consumes these keys (may be null — key must exist)
    expected_keys = [
        "soc_recommendation",
        "ca125_intelligence",
        "trials",
        "wiwfm",
        "next_test_recommender",
        "hint_tiles",
        "mechanism_map",
        "sae_features",
        "resistance_playbook",
        "resistance_alert",
        "resistance_prediction",
    ]
    for k in expected_keys:
        if k not in body:
            blockers.append(f"MISSING_TOP_KEY:{k}")
        elif body.get(k) is None:
            blockers.append(f"NULL_TOP_KEY:{k}")
    summary = body.get("summary") if isinstance(body.get("summary"), dict) else {}
    ngs_status = summary.get("ngs_status")
    wiwfm = body.get("wiwfm") if isinstance(body.get("wiwfm"), dict) else None
    if wiwfm is None and ngs_status == "available":
        blockers.append("WIWFM_NULL_DESPITE_NGS_AVAILABLE")
    if wiwfm is not None:
        blockers.append(f"WIWFM_STATUS_OBSERVED:{wiwfm.get('status')}")
        if not (
            "drugs" in wiwfm
            or "recommendations" in wiwfm
            or wiwfm.get("status") in ("awaiting_ngs", "preview_l1", "ok", "ready", "success")
        ):
            blockers.append("WIWFM_SHAPE_UNEXPECTED")
    trials = body.get("trials")
    if isinstance(trials, dict):
        nested = trials.get("trials")
        note = (trials.get("summary") or {}).get("note") if isinstance(trials.get("summary"), dict) else None
        blockers.append(f"TRIALS_NESTED_COUNT:{len(nested) if isinstance(nested, list) else 'NA'}")
        if note:
            blockers.append(f"TRIALS_NOTE_OBSERVED:{note}")
    elif isinstance(trials, list):
        blockers.append(f"TRIALS_LIST_COUNT:{len(trials)}")
    return blockers


def audit_therapy_fit_bundle(body: Any) -> List[str]:
    blockers: List[str] = []
    if not isinstance(body, dict):
        return ["RESPONSE_NOT_OBJECT"]
    for k in ("tests_needed", "patient_context", "levels"):
        if k not in body:
            blockers.append(f"MISSING_TOP_KEY:{k}")
    levels = body.get("levels") if isinstance(body.get("levels"), dict) else {}
    if "L1" not in levels:
        blockers.append("MISSING_LEVELS_L1")
    else:
        l1 = levels["L1"] if isinstance(levels["L1"], dict) else {}
        if "completeness" not in l1:
            blockers.append("MISSING_L1_COMPLETENESS")
        if "inputs_used" not in l1:
            blockers.append("MISSING_L1_INPUTS_USED")
    return blockers


def audit_trials_search(body: Any) -> List[str]:
    blockers: List[str] = []
    if not isinstance(body, dict):
        return ["RESPONSE_NOT_OBJECT"]
    if "trials" not in body and "results" not in body:
        blockers.append("MISSING_TRIALS_LIST")
    return blockers


def audit_efficacy(body: Any) -> List[str]:
    blockers: List[str] = []
    if not isinstance(body, dict):
        return ["RESPONSE_NOT_OBJECT"]
    if "drugs" not in body:
        blockers.append("MISSING_DRUGS")
    return blockers


def main() -> int:
    summary: Dict[str, Any] = {
        "generated_at_utc": utc_now(),
        "api_root": API_ROOT,
        "schema_version": "fe_e2e_backend_audit.v1",
        "cases": [],
        "overall_verdict": "FAIL",
        "blockers": [],
        "notes": [
            "Audits live backend responses consumed by FE pages/hooks.",
            "Repo vitest orchestrator.e2e.test.js is mock-only and is NOT counted as E2E evidence.",
        ],
    }

    pre_ngs_cc = {
        "stage": "IVB",
        "treatment_line": "either",
        "germline_status": "negative",
        "location_state": "NY",
        "ca125_value": float(os.environ.get("CA125_BUST", "2842.0")),
        "has_ascites": True,
        "has_peritoneal_disease": True,
        "tumor_context": {
            "msi_status": "MSS",
            "pd_l1_cps": 10,
            "er_percent": 50,
            "hrd_score": None,
            "tmb": None,
            "somatic_mutations": [
                {"gene": "TP53", "hgvs_p": None, "evidence": "IHC mutant-type favored"}
            ],
        },
        "germline_variants": [
            {
                "gene": "MBD4",
                "variant": "p.K431Nfs*54",
                "classification": "pathogenic",
                "zygosity": "homozygous",
            }
        ],
        "include_trials": True,
        "include_soc": True,
        "include_ca125": True,
        "include_wiwfm": True,
        "include_io_selection": False,
        "include_food": False,
        "include_resistance": True,
        "include_resistance_prediction": False,
        "max_trials": 5,
        "skip_auxiliary_parallel_requests": True,
    }

    post_ngs_cc = {
        **pre_ngs_cc,
        "tumor_context": {
            "msi_status": "MSS",
            "pd_l1_cps": 10,
            "er_percent": 50,
            "hrd_score": 58,
            "tmb": 3.2,
            "somatic_mutations": [
                {
                    "gene": "BRCA1",
                    "hgvs_p": "p.C61G",
                    "variant_type": "missense",
                    "pathogenicity": "pathogenic",
                    "chrom": "17",
                    "pos": 43057063,
                    "ref": "C",
                    "alt": "G",
                },
                {
                    "gene": "TP53",
                    "hgvs_p": "p.R273H",
                    "chrom": "17",
                    "pos": 7673803,
                    "ref": "C",
                    "alt": "T",
                },
            ],
        },
        "include_resistance_prediction": True,
    }

    cases = [
        {
            "id": "health",
            "method": "GET",
            "path": "/health",
            "body": None,
            "auditor": lambda b: [] if isinstance(b, dict) else ["RESPONSE_NOT_OBJECT"],
            "fe_consumers": ["boot probe"],
        },
        {
            "id": "therapy_fit_bundle_l1",
            "method": "POST",
            "path": "/api/ayesha/therapy-fit/bundle",
            "params": {
                "level": "l1",
                "include_synthetic_lethality": "false",
                "efficacy_mode": "fast",
            },
            "body": {},
            "auditor": audit_therapy_fit_bundle,
            "fe_consumers": [
                "useTumorBoardBundle.js",
                "AyeshaTestsUnlocks / therapy-fit pages",
            ],
        },
        {
            "id": "complete_care_v2_pre_ngs",
            "method": "POST",
            "path": "/api/ayesha/complete_care_v2",
            "body": pre_ngs_cc,
            "auditor": audit_complete_care,
            "fe_consumers": [
                "AyeshaCompleteCare.jsx",
                "UniversalCompleteCare.jsx",
                "useCompleteCareOrchestrator.js",
                "useMoatPatientDashboard.js",
            ],
        },
        {
            "id": "complete_care_v2_post_ngs",
            "method": "POST",
            "path": "/api/ayesha/complete_care_v2",
            "body": post_ngs_cc,
            "auditor": audit_complete_care,
            "fe_consumers": [
                "AyeshaCompleteCare.jsx",
                "AyeshaHolisticScoring.jsx (mechanism vector source)",
            ],
        },
        {
            "id": "ayesha_trials_search",
            "method": "POST",
            "path": "/api/ayesha/trials/search",
            "body": {
                "stage": "IVB",
                "treatment_line": "first-line",
                "location_state": "NY",
                "ca125_value": 2842.0,
                "germline_status": "negative",
                "max_results": 5,
            },
            "auditor": audit_trials_search,
            "fe_consumers": [
                "AyeshaTrialExplorer.jsx",
                "AyeshaHolisticScoring.jsx",
            ],
        },
        {
            "id": "efficacy_predict_braf",
            "method": "POST",
            "path": "/api/efficacy/predict",
            "body": {
                "model_id": "evo2_1b",
                "mutations": [
                    {
                        "gene": "BRAF",
                        "hgvs_p": "V600E",
                        "chrom": "7",
                        "pos": 140453136,
                        "ref": "T",
                        "alt": "A",
                    }
                ],
                "options": {"adaptive": True, "ensemble": False},
            },
            "auditor": audit_efficacy,
            "fe_consumers": ["TherapyFitPage / MyelomaDigitalTwin / CoPilot intents"],
        },
        {
            "id": "metastasis_health",
            "method": "GET",
            "path": "/api/metastasis/health",
            "body": None,
            "auditor": lambda b: [] if isinstance(b, dict) else ["RESPONSE_NOT_OBJECT"],
            "fe_consumers": ["MetastasisDashboard / useMetastasis.js"],
        },
        {
            "id": "metastasis_assess_missing_patient",
            "method": "POST",
            "path": "/api/metastasis/assess",
            "body": {"patient_id": "", "mutations": []},
            "auditor": lambda b: [],  # expect fail-closed HTTP or explicit error
            "fe_consumers": ["useMetastasis.js MISSING_PATIENT_ID path"],
            "expect_http_in": {400, 422, 200},  # 200 only if BE returns structured error
        },
    ]

    hard_fail_ids = {
        "health",
        "therapy_fit_bundle_l1",
        "complete_care_v2_pre_ngs",
        "complete_care_v2_post_ngs",
        "ayesha_trials_search",
    }

    with httpx.Client(timeout=TIMEOUT) as client:
        for case in cases:
            cid = case["id"]
            status, body, elapsed, err = call(
                client,
                case["method"],
                case["path"],
                json_body=case.get("body"),
                params=case.get("params"),
            )
            expect = case.get("expect_http_in") or {200}
            http_ok = status in expect
            shape_blockers = case["auditor"](body) if http_ok and status == 200 else []
            if not http_ok:
                shape_blockers = [f"HTTP_{status}"] + ([f"TRANSPORT:{err}"] if err else []) + shape_blockers

            # For metastasis missing patient: if 200, require explicit error signal
            if cid == "metastasis_assess_missing_patient" and status == 200:
                text = json.dumps(body).lower()
                if "error" not in text and "missing" not in text and "required" not in text:
                    shape_blockers.append("SOFT_ACCEPT_EMPTY_PATIENT")

            receipt = save_receipt(
                cid,
                {
                    "request": {
                        "method": case["method"],
                        "path": case["path"],
                        "params": case.get("params"),
                        "body": case.get("body"),
                    },
                    "http_status": status,
                    "elapsed_s": round(elapsed, 3),
                    "response": body,
                    "fe_consumers": case["fe_consumers"],
                    "blockers": shape_blockers,
                },
                {"http_status": status, "elapsed_s": round(elapsed, 3)},
            )

            case_verdict = "PASS" if http_ok and not [
                b for b in shape_blockers if not b.startswith("ABSENT_OPTIONAL:") and not b.startswith("WIWFM_STATUS_OBSERVED:")
            ] else "FAIL"
            # ABSENT_OPTIONAL and status observations do not fail the case alone
            hard_blockers = [
                b
                for b in shape_blockers
                if not b.startswith("ABSENT_OPTIONAL:")
                and not b.startswith("WIWFM_STATUS_OBSERVED:")
                and not b.startswith("NULL_TOP_KEY:")  # key present, value null — FE handles
                and not b.startswith("TRIALS_NESTED_COUNT:")
                and not b.startswith("TRIALS_LIST_COUNT:")
                and not b.startswith("TRIALS_NOTE_OBSERVED:")
            ]
            case_verdict = "PASS" if http_ok and not hard_blockers else "FAIL"

            summary["cases"].append(
                {
                    "id": cid,
                    "verdict": case_verdict,
                    "http_status": status,
                    "elapsed_s": round(elapsed, 3),
                    "blockers": shape_blockers,
                    "hard_blockers": hard_blockers,
                    "receipt": receipt,
                    "fe_consumers": case["fe_consumers"],
                }
            )
            if case_verdict != "PASS" and cid in hard_fail_ids:
                summary["blockers"].append(f"{cid}:{','.join(hard_blockers) or 'FAIL'}")

    passed = sum(1 for c in summary["cases"] if c["verdict"] == "PASS")
    total = len(summary["cases"])
    critical_failed = [
        c["id"] for c in summary["cases"] if c["id"] in hard_fail_ids and c["verdict"] != "PASS"
    ]
    summary["passed"] = passed
    summary["total"] = total
    summary["critical_failed"] = critical_failed
    summary["overall_verdict"] = "PASS" if not critical_failed else "FAIL"

    out = OUT_DIR / "FE_E2E_BACKEND_AUDIT_SUMMARY.json"
    out.write_text(json.dumps(summary, indent=2, default=str))
    (ARTIFACT_DIR / "FE_E2E_BACKEND_AUDIT_SUMMARY.json").write_text(
        json.dumps(summary, indent=2, default=str)
    )

    print(json.dumps({"overall_verdict": summary["overall_verdict"], "passed": passed, "total": total, "critical_failed": critical_failed, "summary": str(out)}, indent=2))
    return 0 if summary["overall_verdict"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
