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
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

# httpx only required for live HTTP runs; GATE_ONLY=1 must work in CI without it.
try:
    import httpx  # type: ignore
except ImportError:  # pragma: no cover
    httpx = None  # type: ignore

API_ROOT = os.environ.get("API_ROOT", "http://127.0.0.1:8000").rstrip("/")
OUT_DIR = Path(__file__).resolve().parent
REPO_ROOT = OUT_DIR.parents[2]
ARTIFACT_DIR = Path("/opt/cursor/artifacts/fe_e2e_backend_audit")
OUT_DIR.mkdir(parents=True, exist_ok=True)
try:
    ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)
except OSError:
    ARTIFACT_DIR = OUT_DIR / "_artifacts"
    ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)

TIMEOUT = float(os.environ.get("E2E_TIMEOUT_S", "180"))
# GATE_ONLY=1 → skip live HTTP; run skill gates against committed receipts only.
GATE_ONLY = os.environ.get("GATE_ONLY", "").strip() in ("1", "true", "TRUE", "yes")

SKILLS_ROOT = REPO_ROOT / ".cursor" / "skills"
ARM_SCRIPT = SKILLS_ROOT / "force-skill-gates-armed" / "scripts" / "arm_default_gates.py"
IRON_SCRIPT = SKILLS_ROOT / "anti-sandbagging-iron-cage" / "scripts" / "audit_receipt_gate.py"
DELIV_SCRIPT = SKILLS_ROOT / "delivery-claim-verifier" / "scripts" / "verify_delivery_claims.py"
CLAIMS_PATH = OUT_DIR / "delivery_claims.json"
CRITICAL_RECEIPTS = (
    "therapy_fit_bundle_l1.json",
    "complete_care_v2_pre_ngs.json",
    "complete_care_v2_post_ngs.json",
)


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
    client: Any,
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


def _run_cmd(argv: List[str], cwd: Path) -> Dict[str, Any]:
    proc = subprocess.run(
        argv,
        cwd=str(cwd),
        capture_output=True,
        text=True,
        check=False,
    )
    return {
        "argv": argv,
        "exit_code": proc.returncode,
        "stdout_tail": (proc.stdout or "")[-4000:],
        "stderr_tail": (proc.stderr or "")[-2000:],
    }


def run_skill_gates() -> Dict[str, Any]:
    """Arm + iron-cage receipts + delivery claims. Catalog arm alone is insufficient."""
    gates: Dict[str, Any] = {
        "schema_version": "fe_e2e_skill_gates.v1",
        "armed": None,
        "iron_cage": [],
        "delivery": None,
        "gate_status": "FAIL",
        "blockers": [],
    }
    armed_out = REPO_ROOT / "docs" / "proofs" / "SKILLS_ARMED.json"
    if not ARM_SCRIPT.is_file():
        gates["blockers"].append(f"MISSING_ARM_SCRIPT:{ARM_SCRIPT}")
        return gates
    arm = _run_cmd(
        [
            sys.executable,
            str(ARM_SCRIPT),
            "--task",
            "fe-e2e-backend-audit",
            "--out",
            str(armed_out),
        ],
        REPO_ROOT,
    )
    gates["armed"] = {
        **arm,
        "artifact": str(armed_out),
    }
    if arm["exit_code"] != 0 or not armed_out.is_file():
        gates["blockers"].append("ARM_FAILED")
        return gates
    try:
        armed_doc = json.loads(armed_out.read_text(encoding="utf-8"))
        if armed_doc.get("verdict") != "ARMED":
            gates["blockers"].append(f"NOT_ARMED:{armed_doc.get('verdict')}")
            return gates
        gates["armed"]["verdict"] = "ARMED"
        gates["armed"]["sha256"] = sha256_bytes(armed_out.read_bytes())
    except (json.JSONDecodeError, OSError) as exc:
        gates["blockers"].append(f"ARMED_READ_ERROR:{exc}")
        return gates

    if not IRON_SCRIPT.is_file():
        gates["blockers"].append(f"MISSING_IRON_SCRIPT:{IRON_SCRIPT}")
        return gates
    for name in CRITICAL_RECEIPTS:
        receipt = OUT_DIR / name
        report_path = OUT_DIR / f"AUDIT_GATE_{Path(name).stem}.json"
        if not receipt.is_file():
            gates["blockers"].append(f"MISSING_RECEIPT:{name}")
            gates["iron_cage"].append({"receipt": name, "exit_code": 1, "detail": "missing"})
            continue
        required = "response" if name.startswith("therapy_fit") or name.startswith("complete_care") else ""
        argv = [
            sys.executable,
            str(IRON_SCRIPT),
            "--receipt",
            str(receipt),
            "--out",
            str(report_path),
        ]
        if required:
            argv.extend(["--required-keys", required])
        if name.startswith("therapy_fit"):
            # Wrapped receipt: require response object present (Door-1 consumer).
            pass
        iron = _run_cmd(argv, REPO_ROOT)
        gates["iron_cage"].append(
            {
                "receipt": name,
                "report": str(report_path),
                "exit_code": iron["exit_code"],
                "stdout_tail": iron["stdout_tail"][-1500:],
            }
        )
        if iron["exit_code"] != 0:
            gates["blockers"].append(f"IRON_REJECT:{name}")

    if not DELIV_SCRIPT.is_file():
        gates["blockers"].append(f"MISSING_DELIV_SCRIPT:{DELIV_SCRIPT}")
        return gates
    if not CLAIMS_PATH.is_file():
        gates["blockers"].append(f"MISSING_CLAIMS:{CLAIMS_PATH}")
        return gates
    verdict_path = OUT_DIR / "delivery_verdict.json"
    deliv = _run_cmd(
        [
            sys.executable,
            str(DELIV_SCRIPT),
            "--claims",
            str(CLAIMS_PATH),
            "--out",
            str(verdict_path),
        ],
        REPO_ROOT,
    )
    gates["delivery"] = {
        **deliv,
        "claims": str(CLAIMS_PATH),
        "verdict": str(verdict_path),
    }
    if deliv["exit_code"] != 0:
        gates["blockers"].append("DELIVERY_GATE_FAIL")
    elif verdict_path.is_file():
        try:
            vdoc = json.loads(verdict_path.read_text(encoding="utf-8"))
            gates["delivery"]["gate_status"] = vdoc.get("gate_status")
            if vdoc.get("gate_status") != "PASS":
                gates["blockers"].append(f"DELIVERY_STATUS:{vdoc.get('gate_status')}")
        except (json.JSONDecodeError, OSError) as exc:
            gates["blockers"].append(f"DELIVERY_READ_ERROR:{exc}")

    gates["gate_status"] = "PASS" if not gates["blockers"] else "FAIL"
    return gates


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
    # Tumor-board / critical path: no soft NULL/trials exemptions.
    no_soft_exempt_ids = {
        "therapy_fit_bundle_l1",
        "complete_care_v2_pre_ngs",
        "complete_care_v2_post_ngs",
        "ayesha_trials_search",
    }

    summary["gate_only"] = GATE_ONLY
    summary["notes"].append(
        "Skill gates (arm + audit_receipt_gate + verify_delivery_claims) required for overall PASS."
    )

    if not GATE_ONLY:
        if httpx is None:
            print(json.dumps({"error": "httpx_required_for_live_audit"}, indent=2))
            return 2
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

                soft_ok_prefixes = ("ABSENT_OPTIONAL:", "WIWFM_STATUS_OBSERVED:")
                if cid not in no_soft_exempt_ids:
                    soft_ok_prefixes = soft_ok_prefixes + (
                        "NULL_TOP_KEY:",
                        "TRIALS_NESTED_COUNT:",
                        "TRIALS_LIST_COUNT:",
                        "TRIALS_NOTE_OBSERVED:",
                    )
                hard_blockers = [
                    b
                    for b in shape_blockers
                    if not any(b.startswith(p) for p in soft_ok_prefixes)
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
    else:
        summary["notes"].append("GATE_ONLY=1: skipped live HTTP; gating committed receipts.")

    skill_gates = run_skill_gates()
    summary["skill_gates"] = skill_gates
    gate_path = OUT_DIR / "SKILL_GATES_UTILIZATION.json"
    gate_path.write_text(json.dumps(skill_gates, indent=2, default=str))
    (ARTIFACT_DIR / "SKILL_GATES_UTILIZATION.json").write_text(
        json.dumps(skill_gates, indent=2, default=str)
    )
    if skill_gates.get("gate_status") != "PASS":
        summary["blockers"].append(
            "SKILL_GATES:" + ",".join(skill_gates.get("blockers") or ["FAIL"])
        )

    passed = sum(1 for c in summary["cases"] if c["verdict"] == "PASS")
    total = len(summary["cases"])
    critical_failed = [
        c["id"] for c in summary["cases"] if c["id"] in hard_fail_ids and c["verdict"] != "PASS"
    ]
    summary["passed"] = passed
    summary["total"] = total
    summary["critical_failed"] = critical_failed
    shape_ok = GATE_ONLY or not critical_failed
    gates_ok = skill_gates.get("gate_status") == "PASS"
    summary["overall_verdict"] = "PASS" if shape_ok and gates_ok else "FAIL"

    out = OUT_DIR / "FE_E2E_BACKEND_AUDIT_SUMMARY.json"
    out.write_text(json.dumps(summary, indent=2, default=str))
    (ARTIFACT_DIR / "FE_E2E_BACKEND_AUDIT_SUMMARY.json").write_text(
        json.dumps(summary, indent=2, default=str)
    )

    print(
        json.dumps(
            {
                "overall_verdict": summary["overall_verdict"],
                "passed": passed,
                "total": total,
                "critical_failed": critical_failed,
                "skill_gates": skill_gates.get("gate_status"),
                "skill_gate_blockers": skill_gates.get("blockers"),
                "summary": str(out),
                "skill_gates_artifact": str(gate_path),
            },
            indent=2,
        )
    )
    return 0 if summary["overall_verdict"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
