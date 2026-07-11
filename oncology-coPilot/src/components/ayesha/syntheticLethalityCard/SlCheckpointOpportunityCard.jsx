/**
 * SlCheckpointOpportunityCard — ATR/WEE1 (`atr_wee1` axis) opportunity block.
 *
 * FE-PR-B, v0.4.0-alpha PLAN §3. Extracted verbatim from the pre-refactor
 * SyntheticLethalityCard.jsx Opportunities accordion (lines ~240-322 in the
 * FE-PR-A rev), with two additions:
 *   (1) embeds <SlEvidenceMoat auxiliary={row.auxiliary_evidence}/> immediately
 *       above the "Recommended drugs" list.
 *   (2) accepts `matrixRow` (the evidence_matrix row for atr_wee1) so the moat
 *       can render; if matrixRow is null, moat renders nothing and the card
 *       degrades to FE-PR-A behavior.
 *
 * Data source contract:
 *   `open`         — boolean; gates whether this card renders at all. Caller
 *                    computes it from evidence_matrix.rows OR the legacy
 *                    essential_pathways fallback.
 *   `drugs`        — array of `recommended_drugs` filtered to `axis === 'atr_wee1'`
 *   `matrixRow`    — evidence_matrix row for atr_wee1 (or null)
 *   `depmapLines`  — verbatim rationale strings mentioning "DepMap lineage boost"
 *   `levelKey`     — "L1" / "L2" / "L3" for the bundle path caption
 *   `onShowTrials` — optional callback (kind: 'checkpoint_axis')
 *   `missingPayload` — true if bundle has no SL payload at all
 */
import React from 'react';
import {
  Box,
  Button,
  Chip,
  Stack,
  Tooltip,
  Typography,
} from '@mui/material';
import LaunchIcon from '@mui/icons-material/Launch';
import SlEvidenceMoat from './SlEvidenceMoat';

function safeArray(v) {
  return Array.isArray(v) ? v : [];
}

function pct(v) {
  if (typeof v !== 'number' || Number.isNaN(v)) return '—';
  return `${Math.round(v * 100)}%`;
}

function prettyJson(obj) {
  try {
    return JSON.stringify(obj, null, 2);
  } catch {
    return String(obj);
  }
}

export function SlCheckpointOpportunityCard({
  open,
  drugs,
  matrixRow,
  depmapLines,
  levelKey,
  onShowTrials,
  missingPayload,
}) {
  if (missingPayload) {
    return (
      <Box
        data-testid="sl-checkpoint-card-missing"
        sx={{ p: 1.5, borderRadius: 2, border: '1px solid #e2e8f0', bgcolor: '#ffffff' }}
      >
        <Typography sx={{ fontWeight: 900 }}>Checkpoint-axis opportunity</Typography>
        <Typography variant="body2" color="text.secondary" sx={{ mt: 0.5 }}>
          Cannot evaluate: SL payload missing.
        </Typography>
      </Box>
    );
  }

  if (!open) {
    return (
      <Box
        data-testid="sl-checkpoint-card-closed"
        sx={{ p: 1.5, borderRadius: 2, border: '1px solid #e2e8f0', bgcolor: '#ffffff' }}
      >
        <Typography sx={{ fontWeight: 900 }}>Checkpoint-axis opportunity</Typography>
        <Typography variant="body2" color="text.secondary" sx={{ mt: 0.5 }}>
          Not present in this SL payload’s evidence matrix or essential pathways.
        </Typography>
      </Box>
    );
  }

  const rows = safeArray(drugs);
  const lines = safeArray(depmapLines);
  const aux = safeArray(matrixRow?.auxiliary_evidence);

  return (
    <Box
      data-testid="sl-checkpoint-card"
      sx={{ p: 1.5, borderRadius: 2, border: '1px solid #e2e8f0', bgcolor: '#ffffff' }}
    >
      <Stack direction="row" spacing={1} alignItems="center" sx={{ flexWrap: 'wrap' }}>
        <Typography sx={{ fontWeight: 900 }}>Checkpoint-axis opportunity</Typography>
        <Chip size="small" label="Mechanism-aligned (RUO)" color="primary" variant="outlined" />
        <Chip size="small" label="Axis-derived" variant="outlined" />
        {lines.length > 0 ? (
          <Tooltip title={prettyJson(lines)} placement="top" arrow>
            <Chip size="small" label="DepMap boost (verbatim)" variant="outlined" />
          </Tooltip>
        ) : null}
      </Stack>

      <Typography variant="body2" color="text.secondary" sx={{ mt: 0.75 }}>
        Axis: ATR/CHK1 and/or WEE1 — rendered because bundle carries
        <code style={{ padding: '0 4px' }}>axis === "atr_wee1"</code>
        recommended drugs and/or the primary-new-candidate-axis row.
      </Typography>

      {aux.length > 0 ? <SlEvidenceMoat auxiliary={aux} /> : null}

      {rows.length > 0 ? (
        <Box sx={{ mt: 1.25 }}>
          <Typography variant="caption" sx={{ fontWeight: 900, color: 'text.secondary' }}>
            Recommended drugs (verbatim)
          </Typography>
          <Stack spacing={1} sx={{ mt: 0.75 }}>
            {rows.slice(0, 3).map((d, i) => (
              <Box
                key={`${String(d?.drug_name)}-${i}`}
                data-testid={`sl-checkpoint-drug-${String(d?.drug_name || 'unknown')}`}
                sx={{ p: 1, borderRadius: 2, bgcolor: '#f8fafc', border: '1px solid #e2e8f0' }}
              >
                <Stack direction="row" spacing={1} alignItems="center" sx={{ flexWrap: 'wrap' }}>
                  <Typography sx={{ fontWeight: 900 }}>{String(d?.drug_name || 'Drug')}</Typography>
                  <Chip size="small" label={`conf ${pct(d?.confidence)}`} variant="outlined" />
                  <Chip size="small" label={String(d?.approval_status || 'UNKNOWN')} variant="outlined" />
                </Stack>
                <Typography variant="caption" color="text.secondary" sx={{ display: 'block', mt: 0.5 }}>
                  Bundle path: `levels.{levelKey}.synthetic_lethality.recommended_drugs[axis=atr_wee1]`
                </Typography>
                {d?.mechanism ? (
                  <Typography variant="body2" color="text.secondary" sx={{ mt: 0.5 }}>
                    MoA: {String(d.mechanism)}
                  </Typography>
                ) : null}
                {safeArray(d?.rationale).length ? (
                  <Typography variant="body2" color="text.secondary" sx={{ mt: 0.5 }}>
                    {safeArray(d.rationale).slice(0, 2).join(' · ')}
                  </Typography>
                ) : null}
              </Box>
            ))}
          </Stack>
        </Box>
      ) : null}

      <Stack direction="row" spacing={1} sx={{ mt: 1.5, flexWrap: 'wrap' }}>
        <Button
          size="small"
          variant="contained"
          endIcon={<LaunchIcon />}
          onClick={() => (typeof onShowTrials === 'function' ? onShowTrials('checkpoint_axis') : null)}
          disabled={typeof onShowTrials !== 'function'}
        >
          Show trials matching ATR/WEE1 axis
        </Button>
        {typeof onShowTrials !== 'function' ? (
          <Typography variant="caption" color="text.secondary" sx={{ alignSelf: 'center' }}>
            (Hook not provided on this page)
          </Typography>
        ) : null}
      </Stack>
    </Box>
  );
}

export default SlCheckpointOpportunityCard;
