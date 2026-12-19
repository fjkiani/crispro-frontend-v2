/**
 * Confidence / completeness gating — API-driven only (no magic thresholds).
 */

export function isFullConfidenceUnlocked(completeness) {
  if (!completeness) return false;
  const missing = completeness.missing || [];
  if (missing.length > 0) return false;

  const level = String(completeness.level || 'L1').toUpperCase();
  if (level === 'L0' || level === 'L1') return false;

  const cap = completeness.confidence_cap;
  if (cap != null && Number(cap) < 1) return false;

  return true;
}

export function confidenceCapLabel(completeness) {
  const cap = completeness?.confidence_cap;
  if (cap == null || Number(cap) >= 1) return null;
  return `Confidence capped at ${Math.round(Number(cap) * 100)}% until missing inputs are resolved.`;
}