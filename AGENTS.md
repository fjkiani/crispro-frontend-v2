# CrisPRO Agent Hardwire

## FORCE SKILL GATES (NON-OPTIONAL)

Before any audit, metrics ledger, proof artifact under `docs/proofs/`, or
PASS/DONE/validated/complete/shipped language:

1. **Read** `.cursor/skills/force-skill-gates-armed/SKILL.md`
2. **Read** `.cursor/skills/anti-sandbagging-iron-cage/SKILL.md`
3. **Read** `.cursor/skills/statistical-cohort-honesty-gate/SKILL.md`
4. **Read** `.cursor/skills/delivery-claim-verifier/SKILL.md`
5. **Run:**

```bash
python3 .cursor/skills/force-skill-gates-armed/scripts/arm_default_gates.py \
  --task "<task-id>" \
  --out docs/proofs/SKILLS_ARMED.json
```

6. Cite `SKILLS_ARMED: verdict=ARMED artifact=docs/proofs/SKILLS_ARMED.json sha256=<hex>`
7. Run the three gate scripts against on-disk receipts before any PASS claim.

If `verdict=NOT_ARMED` → **STOP**. Catalog presence is not compliance.

## Hardwire Proof — Path B Required

Healthy arm (Path A) is not enough. Prove fail-closed with exclusive sabotage:

```bash
python3 .cursor/skills/force-skill-gates-armed/scripts/prove_hardwire.py
```

**Path B (required):** `--exclusive-skills-root` after deleting
`delivery-claim-verifier/SKILL.md` in an isolated skills copy →
`verdict=NOT_ARMED` / exit **1** / blocker `MISSING_SKILL_MD:delivery-claim-verifier`
→ `docs/proofs/SKILLS_ARMED_SABOTAGE.json`.

Overall must be PASS in `docs/proofs/FORCE_SKILL_GATES_HARDWIRE_PROOF.json`.

See also: `.cursor/rules/doctrine/FORCE_SKILL_GATES_DEFAULT.mdc` (`alwaysApply: true`).
