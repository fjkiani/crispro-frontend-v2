# Confession + gut (frontend)

Skills were already wired. Deflection was unasked CI theater + soft FE paths. Full confession with crispro receipts: see companion doc on crispro `docs/proofs/DEFLECTION_CONFESSION_GUT_COMFORT.md`.

## FE gut pass 1

| Soft path | Action |
|---|---|
| armer `scripts/` basename mirror | Removed; skill-pack resolve only |
| `computeSAEVector` | Deleted; `MISSING_MECHANISM_VECTOR` fail-closed |
| `MOCK_USER` / `dummy@example.com` | Removed; `currentUser` null until auth |
| mock triage rows | Empty default |
| Ayesha profile swap on load error | Fail closed |

Re-arm: `SKILLS_ARMED_GUT_COMFORT.json` → ARMED. Hardwire proof → PASS.

## FE gut pass 2 (continue gutting — no more soft defaults)

| Soft path | Action |
|---|---|
| PopulationThreatMatrix / Funnel / RiskPyramid mock rows | Empty + `MISSING_*_DATA` |
| MutationExplorer mock patient IDs | Removed |
| PatientSelection hardcoded AK | Typed ID only; `MISSING_PATIENT_LIST` |
| PatientKnowledgeBase default demo profile | Requires `:patientId` |
| `useMetastasis` / `useMetastasisInterception` DEMO_PATIENT | Refuse; `MISSING_PATIENT_ID` |
| MetastasisDashboard silent DEMO_PATIENT | Explicit `patientId` input; hooks gated |
| HolisticScoring `efflux ?? 0.0` invention | Fail-closed; `vectorIsRunnable` gate on run |
| HolisticScoring soft warning on bundle error | Error + blocked auto vector |
| Home.jsx `ak@ak.com` / `patient@*` persona heuristic | Removed; persona from profile only |

Left gated (dev-only, not production soft default): `VITE_ENABLE_MOCK_AUTH` AK login bypass / auto mock session.
