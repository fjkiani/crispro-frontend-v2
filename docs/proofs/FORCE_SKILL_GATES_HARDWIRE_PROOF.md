# Force Skill Gates Hardwire Proof

- overall_verdict: **PASS**
- path_a (healthy arm): pass=True exit=0 verdict=ARMED
- **path_b (exclusive sabotage): pass=True exit=1 verdict=NOT_ARMED**
  - sabotage: delete `delivery-claim-verifier/SKILL.md` in isolated skills root
  - flags: `--skills-root <tmp> --exclusive-skills-root`
  - blocker: `MISSING_SKILL_MD:delivery-claim-verifier`
  - blocker_matched: True
  - receipt: `docs/proofs/SKILLS_ARMED_SABOTAGE.json`
- hardwire_surfaces: 6/6 PASS
- proof_json: `docs/proofs/FORCE_SKILL_GATES_HARDWIRE_PROOF.json`

Path B is mandatory. Path A alone does not prove fail-closed hardwire.
