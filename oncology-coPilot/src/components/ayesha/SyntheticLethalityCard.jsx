/**
 * SyntheticLethalityCard — top-level tumor-board Synthetic Lethality panel.
 *
 * v0.4.0-alpha PLAN §3 refactor (FE-PR-B). Behavior overview:
 *
 *   1) Prefers `payload.provenance.evidence_matrix.rows` as the source of
 *      truth for axis gating. This is the shape delivered by
 *      crispro-backend-v2 contract `tumor_board.v3.multimodal-with-manuscript-claims`
 *      that the shipped AK MBD4-LOF bundle now uses.
 *
 *   2) Falls back to legacy `payload.essential_pathways` only if
 *      evidence_matrix is empty/absent. When this fallback fires it emits
 *      `console.warn("[SL] ... deprecated in v0.4.0-alpha")` exactly once per
 *      render tree, so integrators still on the old shape see the deprecation
 *      but no error.
 *
 *   3) Axis-derived filtering of `recommended_drugs` (FE-PR-A behavior) is
 *      preserved verbatim; `d.axis` must equal `'atr_wee1'` or `'parp_inhibitors'`.
 *
 *   4) Adds `<AlphaStatCallout/>` at the top of the card (renders iff the
 *      TP53_mutant_only aux entry has p < 0.005 under a primary-new-candidate-axis
 *      row — the AK bundle qualifies with p=0.003002668).
 *
 *   5) Extracts the ATR/WEE1 and PARP opportunity blocks into
 *      SlCheckpointOpportunityCard and SlParpOpportunityCard respectively;
 *      each embeds its evidence subcomponent (SlEvidenceMoat /
 *      MechanismFalsifiedBadge).
 */
import React, { useMemo, useRef, useState } from 'react';
import {
  Accordion,
  AccordionDetails,
  AccordionSummary,
  Box,
  Button,
  Card,
  CardContent,
  Chip,
  Divider,
  Drawer,
  Stack,
  Typography,
} from '@mui/material';
import ExpandMoreIcon from '@mui/icons-material/ExpandMore';
import ScienceIcon from '@mui/icons-material/Science';
import CheckCircleIcon from '@mui/icons-material/CheckCircle';
import CancelIcon from '@mui/icons-material/Cancel';
import ReceiptLongIcon from '@mui/icons-material/ReceiptLong';

import AlphaStatCallout from './syntheticLethalityCard/AlphaStatCallout';
import SlCheckpointOpportunityCard from './syntheticLethalityCard/SlCheckpointOpportunityCard';
import SlParpOpportunityCard from './syntheticLethalityCard/SlParpOpportunityCard';

function safeArray(v) {
  return Array.isArray(v) ? v : [];
}

function safeObj(v) {
  return v && typeof v === 'object' ? v : {};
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

/**
 * Dual-read gate: prefer evidence_matrix.rows; fall back to essential_pathways.
 * Returns { checkpointAxis, parpAxis, matrixRows, source } — `source` is
 * 'evidence_matrix' or 'essential_pathways' or 'none'.
 *
 * Side-effect: emits console.warn exactly once per render when it falls back.
 */
function useAxisGates(payload, warnedRef) {
  return useMemo(() => {
    const matrixRows = safeArray(
      payload?.provenance?.evidence_matrix?.rows
        // Also accept the nested shape that lives under synthetic_lethality
        // in the raw AK bundle (belt-and-suspenders).
        || payload?.synthetic_lethality?.provenance?.evidence_matrix?.rows,
    );
    if (matrixRows.length > 0) {
      const axes = new Set(matrixRows.map((r) => String(r?.axis || '')));
      return {
        checkpointAxis: axes.has('atr_wee1'),
        parpAxis: axes.has('parp_inhibitors'),
        matrixRows,
        source: 'evidence_matrix',
      };
    }

    const essential = safeArray(payload?.essential_pathways);
    if (essential.length > 0) {
      if (warnedRef && !warnedRef.current) {
        warnedRef.current = true;
        // eslint-disable-next-line no-console
        console.warn(
          '[SL] Bundle missing evidence_matrix — falling back to essential_pathways. This path is deprecated in v0.4.0-alpha.',
        );
      }
      const ids = new Set(essential.map((p) => String(p?.pathway_id || '')).filter(Boolean));
      return {
        checkpointAxis: ids.has('ATR') || ids.has('WEE1'),
        parpAxis: ids.has('HR') || ids.has('PARP'),
        matrixRows: [],
        source: 'essential_pathways',
      };
    }

    return { checkpointAxis: false, parpAxis: false, matrixRows: [], source: 'none' };
  }, [payload, warnedRef]);
}

export function SyntheticLethalityCard({ slData, data, onShowTrials, levelKey: levelKeyProp }) {
  const payload = slData || data;
  const detected = payload?.synthetic_lethality_detected === true;
  const levelKey = String(levelKeyProp || 'L1').toUpperCase();

  const prov = safeObj(payload?.provenance);
  const status = String(prov?.status || 'unknown');
  const receiptsOk = status === 'ok';

  const broken = safeArray(payload?.broken_pathways);
  const recs = safeArray(payload?.recommended_drugs);
  const gating = safeObj(payload?.gating);

  const [drawerOpen, setDrawerOpen] = useState(false);
  const warnedRef = useRef(false);

  const { checkpointAxis, parpAxis, matrixRows, source } = useAxisGates(payload, warnedRef);

  // FE-CRIT-001 (FE-PR-A) — axis-based drug filter. Preserved verbatim.
  const checkpointDrugs = useMemo(
    () => recs.filter((d) => String(d?.axis || '') === 'atr_wee1'),
    [recs],
  );
  const parpDrugs = useMemo(
    () => recs.filter((d) => String(d?.axis || '') === 'parp_inhibitors'),
    [recs],
  );

  // Matrix rows for the two axis cards
  const checkpointMatrixRow = useMemo(
    () => matrixRows.find((r) => String(r?.axis || '') === 'atr_wee1') || null,
    [matrixRows],
  );
  const parpMatrixRow = useMemo(
    () => matrixRows.find((r) => String(r?.axis || '') === 'parp_inhibitors') || null,
    [matrixRows],
  );

  const depmapLines = useMemo(() => {
    const lines = [];
    for (const d of checkpointDrugs) {
      for (const r of safeArray(d?.rationale)) {
        if (String(r || '').toLowerCase().includes('depmap lineage boost')) lines.push(String(r));
      }
    }
    return Array.from(new Set(lines));
  }, [checkpointDrugs]);

  const parpGating = safeObj(gating?.parp_axis);
  const parpRequires = safeArray(parpGating?.requires);

  const receipts = useMemo(() => {
    const hgvs = prov?.hgvs_resolution;
    const sent = prov?.sequence_scoring?.variants_sent_to_engine;
    const excluded = prov?.sequence_scoring?.variants_excluded;
    return {
      hgvs_resolution: hgvs,
      variants_sent_to_engine: sent,
      variants_excluded: excluded,
    };
  }, [prov]);

  const missingPayload = !payload;
  const headerMsg = missingPayload
    ? 'SL payload is missing from this bundle.'
    : detected
      ? 'SL signal detected (bundle-derived).'
      : 'No strong SL signal detected (bundle-derived).';

  return (
    <Card sx={{ borderRadius: 3, border: '1px solid #e2e8f0' }} data-testid="synthetic-lethality-card">
      <CardContent>
        <Box sx={{ display: 'flex', alignItems: 'center', gap: 1, mb: 1 }}>
          <ScienceIcon color="primary" />
          <Typography component="h2" variant="h6" sx={{ fontWeight: 900, m: 0 }}>
            Synthetic Lethality (RUO)
          </Typography>
          <Chip size="small" label="RUO" variant="outlined" />
        </Box>

        {/* Signal status bar */}
        <Stack direction="row" spacing={1} sx={{ flexWrap: 'wrap', mb: 2 }}>
          <Chip
            icon={detected ? <CheckCircleIcon /> : <CancelIcon />}
            label={`SL signal: ${detected ? 'Detected' : 'Not detected'}`}
            color={detected ? 'success' : 'default'}
            variant={detected ? 'filled' : 'outlined'}
          />
          <Chip
            icon={<ReceiptLongIcon />}
            label={`Receipts: ${receiptsOk ? 'OK' : status}`}
            color={receiptsOk ? 'success' : 'warning'}
            variant="outlined"
          />
          <Chip
            size="small"
            label={`Source: ${source === 'evidence_matrix' ? 'evidence_matrix (v0.4)' : source === 'essential_pathways' ? 'essential_pathways (legacy)' : 'none'}`}
            variant="outlined"
            data-testid="sl-gate-source-chip"
          />
          <Button size="small" variant="text" onClick={() => setDrawerOpen(true)} disabled={!payload}>
            Show raw SL receipts
          </Button>
        </Stack>

        <Typography variant="body2" color="text.secondary" sx={{ mb: 2 }}>
          {headerMsg}
        </Typography>

        {/* AlphaStatCallout — no-op unless the evidence_matrix carries the
            TP53_mutant_only aux entry with p < 0.005 under a
            primary_new_candidate_axis row. AK bundle triggers this. */}
        <AlphaStatCallout evidenceMatrix={payload?.provenance?.evidence_matrix} />

        <Drawer anchor="right" open={drawerOpen} onClose={() => setDrawerOpen(false)}>
          <Box sx={{ width: { xs: 340, sm: 520 }, p: 2 }}>
            <Typography variant="h6" sx={{ fontWeight: 900, mb: 1 }}>
              Receipts (verbatim; no inference)
            </Typography>
            <Typography variant="body2" color="text.secondary" sx={{ mb: 2 }}>
              These are excerpted directly from the SL payload.
            </Typography>
            <Divider sx={{ mb: 2 }} />

            <Typography variant="subtitle2" sx={{ fontWeight: 900 }}>
              `hgvs_resolution`
            </Typography>
            <Box component="pre" sx={{ mt: 1, p: 1.5, bgcolor: '#0b1220', color: '#e2e8f0', borderRadius: 2, overflow: 'auto' }}>
              {prettyJson(receipts.hgvs_resolution)}
            </Box>

            <Typography variant="subtitle2" sx={{ fontWeight: 900, mt: 2 }}>
              `variants_sent_to_engine`
            </Typography>
            <Box component="pre" sx={{ mt: 1, p: 1.5, bgcolor: '#0b1220', color: '#e2e8f0', borderRadius: 2, overflow: 'auto' }}>
              {prettyJson(receipts.variants_sent_to_engine)}
            </Box>

            <Typography variant="subtitle2" sx={{ fontWeight: 900, mt: 2 }}>
              `variants_excluded`
            </Typography>
            <Box component="pre" sx={{ mt: 1, p: 1.5, bgcolor: '#0b1220', color: '#e2e8f0', borderRadius: 2, overflow: 'auto' }}>
              {prettyJson(receipts.variants_excluded)}
            </Box>
          </Box>
        </Drawer>

        {/* 3 stacked blocks (always expanded; patient-safe) */}
        <Accordion defaultExpanded sx={{ mb: 1.5 }}>
          <AccordionSummary expandIcon={<ExpandMoreIcon />}>
            <Typography sx={{ fontWeight: 900 }}>What’s broken (inputs → disruption)</Typography>
          </AccordionSummary>
          <AccordionDetails>
            {missingPayload ? (
              <Typography variant="body2" color="text.secondary">
                Missing: `levels.{levelKey}.synthetic_lethality` in bundle.
              </Typography>
            ) : broken.length === 0 ? (
              <Typography variant="body2" color="text.secondary">
                No broken pathways reported.
              </Typography>
            ) : (
              <Stack spacing={1}>
                {broken.map((p, idx) => {
                  const pid = String(p?.pathway_id || '');
                  const unmapped = pid === 'UNKNOWN';
                  return (
                    <Box
                      key={`${pid}-${idx}`}
                      sx={{
                        p: 1.5,
                        borderRadius: 2,
                        border: '1px solid',
                        borderColor: unmapped ? '#cbd5e1' : '#e2e8f0',
                        bgcolor: unmapped ? '#f8fafc' : '#ffffff',
                      }}
                    >
                      <Stack direction="row" spacing={1} alignItems="center" sx={{ flexWrap: 'wrap' }}>
                        <Typography sx={{ fontWeight: 900 }}>
                          {unmapped ? 'Unmapped/VUS pathway impact' : String(p?.pathway_name || pid || 'Pathway')}
                        </Typography>
                        <Chip size="small" label={String(p?.status || 'unknown')} variant="outlined" />
                        <Chip size="small" label={`disruption ${pct(p?.disruption_score)}`} variant="outlined" />
                      </Stack>
                      <Typography variant="body2" color="text.secondary" sx={{ mt: 0.5 }}>
                        Genes: {safeArray(p?.genes_affected).filter(Boolean).join(', ') || '—'}
                      </Typography>
                    </Box>
                  );
                })}
              </Stack>
            )}
          </AccordionDetails>
        </Accordion>

        <Accordion defaultExpanded sx={{ mb: 1.5 }}>
          <AccordionSummary expandIcon={<ExpandMoreIcon />}>
            <Typography sx={{ fontWeight: 900 }}>Opportunities (axis-derived from evidence matrix)</Typography>
          </AccordionSummary>
          <AccordionDetails>
            <Stack spacing={1.5}>
              <SlCheckpointOpportunityCard
                open={checkpointAxis}
                drugs={checkpointDrugs}
                matrixRow={checkpointMatrixRow}
                depmapLines={depmapLines}
                levelKey={levelKey}
                onShowTrials={onShowTrials}
                missingPayload={missingPayload}
              />
              <SlParpOpportunityCard
                open={parpAxis}
                drugs={parpDrugs}
                matrixRow={parpMatrixRow}
                parpRequires={parpRequires}
                onCrossLink={(kind) => (typeof onShowTrials === 'function' ? onShowTrials(kind) : null)}
                missingPayload={missingPayload}
              />
            </Stack>
          </AccordionDetails>
        </Accordion>

        <Accordion defaultExpanded>
          <AccordionSummary expandIcon={<ExpandMoreIcon />}>
            <Typography sx={{ fontWeight: 900 }}>What tests to order next (highest yield)</Typography>
          </AccordionSummary>
          <AccordionDetails>
            <Typography variant="body2" color="text.secondary" sx={{ mb: 1 }}>
              Rendered as coordination prompts (RUO). These align to the gating and receipts shown above.
            </Typography>
            <Box component="ul" sx={{ m: 0, pl: 2 }}>
              <li>
                <Typography variant="body2">
                  <strong>Confirm MBD4 is truly inactivated in the tumor</strong> — Tumor NGS should clarify this with copy number + VAF context (second hit / LOH).
                </Typography>
              </li>
              <li>
                <Typography variant="body2">
                  <strong>Zygosity / LOH / second hit</strong> — biallelic loss matters a lot for repair genes; consider matched normal if feasible.
                </Typography>
              </li>
              <li>
                <Typography variant="body2">
                  <strong>HRD testing</strong> — if HRD is high, PARP sensitivity becomes more defensible (and not just “BER → PARP” logic).
                </Typography>
              </li>
              <li>
                <Typography variant="body2">
                  <strong>Genomic instability / mutational-signature support</strong> — look for signatures consistent with DNA repair defects (plus overall TMB context).
                </Typography>
              </li>
              <li>
                <Typography variant="body2">
                  <strong>Functional evidence (research setting)</strong> — RAD51 foci / replication stress markers (γ‑H2AX), or ex vivo sensitivity assays.
                </Typography>
              </li>
            </Box>
          </AccordionDetails>
        </Accordion>
      </CardContent>
    </Card>
  );
}

export default SyntheticLethalityCard;
