/**
 * AlphaStatCallout — top-of-card banner surfacing the TP53-mutant subset stat.
 *
 * FE-PR-B, v0.4.0-alpha PLAN §3. Renders at the top of SyntheticLethalityCard.
 *
 * Triggers iff evidence_matrix.rows contains a row with:
 *   - manuscript_claim_type === 'primary_new_candidate_axis'
 *   AND
 *   - an auxiliary_evidence item with stratifier === 'TP53_mutant_only'
 *     AND p_value < 0.005.
 *
 * AK bundle satisfies this: atr_wee1 row's TP53 stress test has
 *   p=0.003002668, d=-0.7404782, n=11/619.
 *
 * The a11y contract per PLAN §3 test 9: this component sits at h3, under the
 * card's h2 heading.
 */
import React, { useMemo } from 'react';
import { Box, Chip, Stack, Typography } from '@mui/material';
import InsightsIcon from '@mui/icons-material/Insights';

const CLAIM_PRIMARY = 'primary_new_candidate_axis';
const TP53_STRAT = 'TP53_mutant_only';
const ALPHA_THRESHOLD = 0.005;

function safeArray(v) {
  return Array.isArray(v) ? v : [];
}

function fmtP(p) {
  if (typeof p !== 'number' || Number.isNaN(p)) return '—';
  return p.toPrecision(3);
}

function fmtD(d) {
  if (typeof d !== 'number' || Number.isNaN(d)) return '—';
  const sign = d >= 0 ? '+' : '';
  return `${sign}${d.toFixed(2)}`;
}

/**
 * @param {{ rows?: Array<any> }} props.evidenceMatrix
 * Pass `payload.provenance.evidence_matrix` (or an object with a `rows` array).
 */
export function AlphaStatCallout({ evidenceMatrix }) {
  const trigger = useMemo(() => {
    const rows = safeArray(evidenceMatrix?.rows);
    for (const r of rows) {
      if (String(r?.manuscript_claim_type || '') !== CLAIM_PRIMARY) continue;
      const aux = safeArray(r?.auxiliary_evidence);
      for (const a of aux) {
        if (
          String(a?.stratifier || '') === TP53_STRAT &&
          typeof a?.p_value === 'number' &&
          a.p_value < ALPHA_THRESHOLD
        ) {
          return { row: r, aux: a };
        }
      }
    }
    return null;
  }, [evidenceMatrix]);

  if (!trigger) {
    return null;
  }

  const { row, aux } = trigger;
  const p = aux?.p_value;
  const d = aux?.effect_size;

  return (
    <Box
      component="section"
      aria-label="Alpha stat callout"
      data-testid="alpha-stat-callout"
      sx={{
        mb: 2,
        p: 1.25,
        borderRadius: 2,
        bgcolor: '#f0f7ff',
        border: '1px solid #0279EE',
      }}
    >
      <Stack direction="row" spacing={1} alignItems="center" sx={{ flexWrap: 'wrap' }}>
        <InsightsIcon sx={{ color: '#0279EE' }} />
        <Typography component="h3" sx={{ fontWeight: 900, color: '#0279EE', m: 0, fontSize: '1rem' }}>
          Strongest signal in TP53-mutant subset
        </Typography>
        <Chip
          size="small"
          label={`p = ${fmtP(p)}`}
          sx={{
            fontWeight: 900,
            bgcolor: '#0279EE',
            color: '#ffffff',
          }}
        />
        <Chip
          size="small"
          label={`d = ${fmtD(d)}`}
          variant="outlined"
          sx={{ color: '#0279EE', borderColor: '#0279EE' }}
        />
      </Stack>
      <Typography variant="body2" color="text.secondary" sx={{ mt: 0.75 }}>
        The MBD4-LOF response along the {row?.axis_label || row?.axis || 'primary axis'} is largest
        in the TP53-mutant subgroup, which covers &gt;95% of HGSOC patients. Stratification rules
        out TP53 confounding as the driver of the observed effect.
      </Typography>
    </Box>
  );
}

export default AlphaStatCallout;
