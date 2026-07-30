/**
 * SlEvidenceMoat — 6-row auxiliary-evidence table for the ATR/WEE1 axis.
 *
 * FE-PR-B, v0.4.0-alpha PLAN §3. Renders inside SlCheckpointOpportunityCard.
 *
 * Data source (verified against the shipped AK MBD4-LOF bundle):
 *   payload.provenance.evidence_matrix.rows[axis=atr_wee1].auxiliary_evidence
 *
 * The AK bundle ships exactly 6 aux entries for atr_wee1:
 *   4 stress_test  (MSI_purge, TP53_mutant_only, leave_one_out_LOF, non_bowel_lineage)
 *   1 axis_partner (MBD4_LOF_vs_WT)
 *   1 falsification_arm (PARP1_expression_LOF_vs_comparator)
 *
 * Behavior:
 *   - TP53 row (stratifier === 'TP53_mutant_only') is PINNED to the top with a
 *     #0279EE 3px left border and an "Alpha stat · HGSOC-relevant" chip, per
 *     PLAN §3. Its p-value renders at 1.15rem bold.
 *   - Formats: 3 sig figs on p_value, 2 decimals + sign on effect_size,
 *     "n_mut / n_wt" for sample size.
 *   - If auxiliary_evidence is empty or missing, renders 0 rows (empty state
 *     handled by the caller).
 */
import React, { useMemo } from 'react';
import { Box, Chip, Stack, Typography } from '@mui/material';

const TP53_STRAT = 'TP53_mutant_only';

function safeArray(v) {
  return Array.isArray(v) ? v : [];
}

function fmtP(p) {
  if (typeof p !== 'number' || Number.isNaN(p)) return '—';
  // 3 significant figures per plan spec
  return p.toPrecision(3);
}

function fmtD(d) {
  if (typeof d !== 'number' || Number.isNaN(d)) return '—';
  const sign = d >= 0 ? '+' : '';
  return `${sign}${d.toFixed(2)}`;
}

function fmtN(nMut, nWt) {
  const m = typeof nMut === 'number' ? nMut : null;
  const w = typeof nWt === 'number' ? nWt : null;
  if (m === null && w === null) return '—';
  return `${m ?? '—'} / ${w ?? '—'}`;
}

export function SlEvidenceMoat({ auxiliary }) {
  const items = safeArray(auxiliary);

  const ordered = useMemo(() => {
    // Pin TP53_mutant_only to top; preserve original ordering for the rest.
    const tp53Idx = items.findIndex(
      (it) => String(it?.stratifier || '') === TP53_STRAT,
    );
    if (tp53Idx <= 0) return items;
    const tp53 = items[tp53Idx];
    const rest = items.filter((_, i) => i !== tp53Idx);
    return [tp53, ...rest];
  }, [items]);

  if (ordered.length === 0) {
    return null;
  }

  return (
    <Box
      component="section"
      aria-label="ATR/WEE1 evidence moat"
      sx={{ mt: 1.5 }}
    >
      <Typography
        variant="caption"
        sx={{ fontWeight: 900, color: 'text.secondary', display: 'block', mb: 0.75 }}
      >
        Evidence moat — auxiliary stress tests + partner + falsification arm
      </Typography>
      <Stack spacing={0.75}>
        {ordered.map((it, i) => {
          const strat = String(it?.stratifier || '');
          const isTP53 = strat === TP53_STRAT;
          const modality = String(it?.modality || '');
          const p = it?.p_value;
          const d = it?.effect_size;
          const summary = it?.summary || '';

          return (
            <Box
              key={`${strat}-${i}`}
              data-testid={`sl-moat-row-${strat || 'unknown'}`}
              sx={{
                p: 1,
                borderRadius: 2,
                border: '1px solid #e2e8f0',
                borderLeft: isTP53 ? '3px solid #0279EE' : '1px solid #e2e8f0',
                bgcolor: isTP53 ? '#f0f7ff' : '#ffffff',
              }}
            >
              <Stack direction="row" spacing={1} alignItems="center" sx={{ flexWrap: 'wrap' }}>
                <Typography sx={{ fontWeight: 900, fontSize: '0.875rem' }}>
                  {strat || '(no stratifier)'}
                </Typography>
                <Chip size="small" label={modality} variant="outlined" />
                {isTP53 ? (
                  <Chip
                    size="small"
                    label="Alpha stat · HGSOC-relevant"
                    color="primary"
                    variant="filled"
                    data-testid="sl-moat-alpha-chip"
                  />
                ) : null}
                <Typography
                  variant="body2"
                  sx={{
                    fontWeight: isTP53 ? 900 : 400,
                    fontSize: isTP53 ? '1.15rem' : '0.875rem',
                    color: isTP53 ? '#0279EE' : 'text.primary',
                  }}
                >
                  p={fmtP(p)}
                </Typography>
                <Typography variant="body2" color="text.secondary">
                  d={fmtD(d)}
                </Typography>
                <Typography variant="body2" color="text.secondary">
                  n={fmtN(it?.n_mut, it?.n_wt)}
                </Typography>
              </Stack>
              {summary ? (
                <Typography variant="caption" color="text.secondary" sx={{ display: 'block', mt: 0.25 }}>
                  {summary}
                </Typography>
              ) : null}
            </Box>
          );
        })}
      </Stack>
    </Box>
  );
}

export default SlEvidenceMoat;
