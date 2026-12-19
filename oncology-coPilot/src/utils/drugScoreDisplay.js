/**
 * Therapy-fit v4 drug score display helpers.
 * Prefer composite_score; never show 0% for NOT_ASSESSABLE / unassessed drugs.
 */

export function isDrugNotAssessable(drug) {
  if (!drug) return true;
  const gs = drug.gate_status || drug.gateStatus || '';
  if (typeof gs === 'string' && gs.startsWith('NOT_ASSESSABLE')) return true;
  if (drug.assessable === false) return true;
  return false;
}

export function resolveDrugDisplayScore(drug) {
  if (!drug || isDrugNotAssessable(drug)) return null;
  const raw = drug.composite_score ?? drug.final_score ?? drug.efficacy_score;
  if (raw == null || Number.isNaN(Number(raw))) return null;
  const n = Number(raw);
  if (isDrugNotAssessable(drug) && n === 0) return null;
  return n;
}

export function formatDrugScorePercent(drug) {
  const score = resolveDrugDisplayScore(drug);
  if (score == null) return '—';
  return `${Math.round(score * 100)}%`;
}