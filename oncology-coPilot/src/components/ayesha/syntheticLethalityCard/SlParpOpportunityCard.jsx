/**
 * SlParpOpportunityCard — PARP-axis opportunity block (falsified for MBD4-LOF).
 *
 * FE-PR-B, v0.4.0-alpha PLAN §3. Extracted verbatim from the pre-refactor
 * SyntheticLethalityCard.jsx Opportunities accordion (lines ~335-390 in the
 * FE-PR-A rev), with one addition:
 *   embeds <MechanismFalsifiedBadge/> immediately above the requirements +
 *   drugs, when the matrixRow claim type is `falsified_mechanism`. The AK
 *   MBD4-LOF bundle carries this claim + a 575-char narrative that must be
 *   rendered verbatim.
 *
 * Data source contract:
 *   `open`         — boolean; gates whether this card renders at all. Caller
 *                    computes it from evidence_matrix.rows OR the legacy
 *                    essential_pathways fallback.
 *   `drugs`        — array of `recommended_drugs` filtered to `axis === 'parp_inhibitors'`
 *   `matrixRow`    — evidence_matrix row for parp_inhibitors (or null)
 *   `parpRequires` — string[] from `payload.gating.parp_axis.requires`
 *   `onCrossLink`  — optional callback that the falsification panel calls when
 *                    the user clicks "See ATR/WEE1 row" cross-link
 *   `missingPayload` — true if bundle has no SL payload at all
 */
import React from 'react';
import {
  Box,
  Chip,
  Stack,
  Typography,
} from '@mui/material';
import MechanismFalsifiedBadge from './MechanismFalsifiedBadge';

function safeArray(v) {
  return Array.isArray(v) ? v : [];
}

export function SlParpOpportunityCard({
  open,
  drugs,
  matrixRow,
  parpRequires,
  onCrossLink,
  missingPayload,
}) {
  if (missingPayload) {
    return (
      <Box
        data-testid="sl-parp-card-missing"
        sx={{ p: 1.5, borderRadius: 2, border: '1px solid #e2e8f0', bgcolor: '#ffffff' }}
      >
        <Typography sx={{ fontWeight: 900 }}>PARP axis</Typography>
        <Typography variant="body2" color="text.secondary" sx={{ mt: 0.5 }}>
          Cannot evaluate: SL payload missing.
        </Typography>
      </Box>
    );
  }

  if (!open) {
    return (
      <Box
        data-testid="sl-parp-card-closed"
        sx={{ p: 1.5, borderRadius: 2, border: '1px solid #e2e8f0', bgcolor: '#ffffff' }}
      >
        <Typography sx={{ fontWeight: 900 }}>PARP axis</Typography>
        <Typography variant="body2" color="text.secondary" sx={{ mt: 0.5 }}>
          Not present in this SL payload’s evidence matrix or essential pathways.
        </Typography>
      </Box>
    );
  }

  const rows = safeArray(drugs);
  const reqs = safeArray(parpRequires);
  const claimType = matrixRow?.manuscript_claim_type;
  const narrative = matrixRow?.falsification_narrative;
  const isFalsified = claimType === 'falsified_mechanism';

  return (
    <Box
      data-testid="sl-parp-card"
      sx={{
        p: 1.5,
        borderRadius: 2,
        border: '1px solid #e2e8f0',
        bgcolor: isFalsified ? '#fef2f2' : '#fff7ed',
      }}
    >
      <Stack direction="row" spacing={1} alignItems="center" sx={{ flexWrap: 'wrap' }}>
        <Typography sx={{ fontWeight: 900 }}>PARP axis</Typography>
        {isFalsified ? (
          <Chip
            size="small"
            label="FALSIFIED — not recommended for this indication"
            color="error"
            variant="outlined"
          />
        ) : (
          <Chip
            size="small"
            label="GATED — requires HRD/platinum phenotype"
            color="warning"
            variant="outlined"
          />
        )}
        <Chip size="small" label="Axis-derived" variant="outlined" />
      </Stack>

      <Typography variant="body2" color="text.secondary" sx={{ mt: 0.75 }}>
        {isFalsified
          ? 'The MBD4-LOF → PARP mechanism has been actively falsified in the manuscript evidence chain (auxiliary arm summary below). Do not promote PARP inhibitors on this mechanistic basis.'
          : 'Even if PARP appears in the evidence matrix, patient-level interpretation should be gated by missing data.'}
      </Typography>

      <MechanismFalsifiedBadge
        claimType={claimType}
        narrative={narrative}
        onCrossLink={onCrossLink}
      />

      {reqs.length > 0 ? (
        <Box sx={{ mt: 1 }}>
          <Typography variant="caption" sx={{ fontWeight: 900, color: 'text.secondary' }}>
            Request missing data (from backend `gating.parp_axis.requires`)
          </Typography>
          <Box component="ul" sx={{ m: 0, pl: 2, mt: 0.5 }}>
            {reqs.map((req) => (
              <li key={req}>
                <Typography variant="body2">{req}</Typography>
              </li>
            ))}
          </Box>
        </Box>
      ) : null}

      {rows.length > 0 ? (
        <Box sx={{ mt: 1 }}>
          <Typography variant="caption" sx={{ fontWeight: 900, color: 'text.secondary' }}>
            Drugs surfaced in this axis (verbatim; RUO — {isFalsified ? 'shown for provenance only' : 'gated'})
          </Typography>
          <Stack spacing={1} sx={{ mt: 0.75 }}>
            {rows.slice(0, 2).map((d, i) => (
              <Box
                key={`${String(d?.drug_name)}-${i}`}
                data-testid={`sl-parp-drug-${String(d?.drug_name || 'unknown')}`}
                sx={{ p: 1, borderRadius: 2, bgcolor: '#fff', border: '1px solid #fed7aa' }}
              >
                <Stack direction="row" spacing={1} alignItems="center" sx={{ flexWrap: 'wrap' }}>
                  <Typography sx={{ fontWeight: 900 }}>{String(d?.drug_name || 'Drug')}</Typography>
                  <Chip size="small" label={String(d?.approval_status || 'UNKNOWN')} variant="outlined" />
                </Stack>
                {d?.clinical_context ? (
                  <Typography variant="body2" color="text.secondary" sx={{ mt: 0.5 }}>
                    Clinical context (gated): {String(d.clinical_context)}
                  </Typography>
                ) : null}
              </Box>
            ))}
          </Stack>
        </Box>
      ) : null}
    </Box>
  );
}

export default SlParpOpportunityCard;
