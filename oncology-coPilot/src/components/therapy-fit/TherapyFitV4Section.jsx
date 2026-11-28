import React, { useCallback, useEffect, useRef, useState } from 'react';
import {
  Accordion,
  AccordionDetails,
  AccordionSummary,
  Alert,
  Box,
  Button,
  Chip,
  CircularProgress,
  Stack,
  Table,
  TableBody,
  TableCell,
  TableHead,
  TableRow,
  ToggleButton,
  ToggleButtonGroup,
  Typography,
} from '@mui/material';
import ExpandMoreIcon from '@mui/icons-material/ExpandMore';
import DoorStateBlacklistPanel from './DoorStateBlacklistPanel';
import {
  buildTherapyFitV4Request,
  fetchPatientChart,
  scoreTherapyFitV4,
  TERMINAL_U1_ARCHETYPE_PRESETS,
} from '../../lib/patientApi';

function fmtNum(v, digits = 3) {
  if (v === null || v === undefined || v === '') return '—';
  const n = Number(v);
  return Number.isFinite(n) ? n.toFixed(digits) : String(v);
}

/** Artifact lock keys ReceiptStrip must surface when present (TERMINAL U1 v2). */
const ARTIFACT_LOCK_DISPLAY = [
  { keys: ['crispro_8d_bilinear_decoder_v2.json', 'crispro_8d_bilinear_decoder_v2'], label: '8D decoder v2' },
  { keys: ['evo2_sae_dosage_v1', 'stage1_evo2_sae_variant_dosage_v1', 'evo2_sae_variant_dosage_v1.json'], label: 'Evo2 SAE dosage v1' },
  { keys: ['multigene_kill_v2', 'stage2_multigene_kill_v2', 'crispro_multigene_kill_v2.json'], label: 'Multigene kill v2' },
  { keys: ['empirical_matrix_v2', 'stage2_empirical_gene_drug_matrix_v2', 'empirical_gene_drug_matrix_v2.json'], label: 'Empirical matrix v2' },
  { keys: ['adc_and_ras_two_door_empirical_v1', 'adc_and_ras_two_door_empirical_v1.json'], label: 'ADC+RAS two-door v1' },
];

/** Priority statistical receipt keys — never truncated away by .slice(0, 4). */
const PRIORITY_RECEIPT_KEYS = [
  'h_plus_v2',
  'p_kill_v2',
  'contradiction_score_v2',
  'g_contra_v2',
  'sl_dosage_weights',
  'adc_3gate_operator',
];

function pickArtifactLockEntry(locks, keys) {
  if (!locks || typeof locks !== 'object') return null;
  for (const k of keys) {
    const v = locks[k];
    if (v == null || v === '') continue;
    if (typeof v === 'string') return { key: k, sha: v };
    if (typeof v === 'object') {
      const sha = v.sha256 || v.canonical_payload_sha256 || v.raw_sha256 || v.hash || null;
      if (sha) return { key: k, sha: String(sha), extra: v };
    }
  }
  return null;
}

function formatReceiptValue(v) {
  if (v == null) return '—';
  if (typeof v === 'number' && Number.isFinite(v)) return Number(v.toFixed(4)).toString();
  if (typeof v === 'boolean') return v ? 'true' : 'false';
  if (typeof v === 'object') {
    try {
      return JSON.stringify(v);
    } catch {
      return String(v);
    }
  }
  return String(v);
}

function TierCompletenessChips({ tierCompleteness }) {
  const tc = tierCompleteness || {};
  const rows = [
    {
      key: 'tier1',
      label: 'T1 Genomics',
      ok: Boolean(tc.tier1_dna_present ?? tc.tier1_dna ?? tc.tier1_genomics),
    },
    {
      key: 'tier2',
      label: 'T2 RNA',
      ok: Boolean(tc.tier2_rna_present ?? tc.tier2_rna),
    },
    {
      key: 'tier3',
      label: 'T3 Kinetics',
      ok: Boolean(tc.tier3_kinetics_present ?? tc.tier3_kinetics),
    },
  ];
  return (
    <Stack direction="row" spacing={1} flexWrap="wrap" useFlexGap sx={{ mb: 1.5 }}>
      {rows.map(({ key, label, ok }) => (
        <Chip
          key={key}
          size="small"
          label={`${label}: ${ok ? 'complete' : 'incomplete'}`}
          color={ok ? 'success' : 'warning'}
          variant={ok ? 'filled' : 'outlined'}
        />
      ))}
    </Stack>
  );
}

function ReceiptStrip({ response }) {
  const twoDoor = response?.two_door_arbiter_receipt;
  const bilinear = response?.bilinear_decoder_receipt;
  const locks = response?.artifact_locks || {};
  const parpGate = response?.parp_falsification_gate;
  const lockRows = ARTIFACT_LOCK_DISPLAY.map(({ keys, label }) => {
    const hit = pickArtifactLockEntry(locks, keys);
    return hit ? { label, ...hit } : null;
  }).filter(Boolean);
  // Fallback legacy decoder SHA if named lock missing
  if (!lockRows.some((r) => r.label === '8D decoder v2')) {
    const legacy =
      locks.decoder_artifact_sha256 || locks.decoder_sha256 || null;
    if (legacy) {
      lockRows.unshift({
        label: '8D decoder v2',
        key: 'decoder_artifact_sha256',
        sha: String(legacy),
      });
    }
  }
  const hasParp = parpGate && typeof parpGate === 'object';
  if (!twoDoor && !bilinear && lockRows.length === 0 && !hasParp) return null;
  return (
    <Accordion
      disableGutters
      data-testid="therapy-fit-receipt-strip"
      sx={{
        mb: 1.5,
        bgcolor: '#0b1220',
        color: '#cbd5e1',
        border: '1px solid #1e293b',
        '&:before': { display: 'none' },
      }}
    >
      <AccordionSummary expandIcon={<ExpandMoreIcon sx={{ color: '#94a3b8' }} />}>
        <Typography variant="subtitle2" sx={{ fontWeight: 700 }}>
          Clinical audit receipts (arbiter / decoder / artifact locks / PARP gate)
        </Typography>
      </AccordionSummary>
      <AccordionDetails>
        <Stack spacing={1}>
          {twoDoor && (
            <Typography variant="caption" component="pre" sx={{ whiteSpace: 'pre-wrap', m: 0 }}>
              two_door_arbiter_receipt: {typeof twoDoor === 'string' ? twoDoor : JSON.stringify(twoDoor, null, 2)}
            </Typography>
          )}
          {bilinear && (
            <Typography variant="caption" component="pre" sx={{ whiteSpace: 'pre-wrap', m: 0 }}>
              bilinear_decoder_receipt: {typeof bilinear === 'string' ? bilinear : JSON.stringify(bilinear, null, 2)}
            </Typography>
          )}
          {lockRows.map((row) => (
            <Typography
              key={row.key}
              variant="caption"
              data-testid={`artifact-lock-${row.key}`}
              sx={{ fontFamily: 'monospace', display: 'block' }}
            >
              {row.label} ({row.key}): {String(row.sha).slice(0, 16)}…
            </Typography>
          ))}
          {hasParp && (
            <Box data-testid="parp-falsification-gate" sx={{ mt: 0.5 }}>
              <Typography variant="caption" sx={{ fontWeight: 700, display: 'block' }}>
                parp_falsification_gate
              </Typography>
              <Stack direction="row" spacing={1} flexWrap="wrap" useFlexGap sx={{ my: 0.5 }}>
                {parpGate.status != null && (
                  <Chip size="small" label={`status: ${parpGate.status}`} />
                )}
                {parpGate.falsified != null && (
                  <Chip
                    size="small"
                    color={parpGate.falsified ? 'error' : 'default'}
                    label={`falsified: ${String(parpGate.falsified)}`}
                  />
                )}
                {parpGate.reason != null && (
                  <Chip
                    size="small"
                    variant="outlined"
                    color={
                      String(parpGate.reason).includes('REVERSION') ||
                      String(parpGate.reason).includes('FALSIFIED')
                        ? 'warning'
                        : 'default'
                    }
                    label={`reason: ${parpGate.reason}`}
                  />
                )}
              </Stack>
              {(parpGate.reason === 'EVO2_READING_FRAME_REVERSION_DETECTED' ||
                parpGate.reason === 'GENOTYPE_FALSIFIED') && (
                <Typography variant="caption" sx={{ color: '#fbbf24', display: 'block' }}>
                  TERMINAL U1 reversion / genotype falsification active — PARP claims gated.
                </Typography>
              )}
            </Box>
          )}
        </Stack>
      </AccordionDetails>
    </Accordion>
  );
}

/**
 * Surface TERMINAL U1 v2 receipts first; never let .slice(0, 4) hide
 * h_plus_v2 / p_kill_v2 / contradiction_score_v2 / adc_3gate_operator / sl_dosage_weights.
 */
export function formatReceiptEntries(statisticalReceipts) {
  if (Array.isArray(statisticalReceipts)) {
    return statisticalReceipts.map((r, ri) => ({
      key: ri,
      text:
        typeof r === 'string'
          ? r
          : `${r.metric_name || 'metric'}: ${fmtNum(r.metric_value)}${
              r.p_value != null ? ` (p=${fmtNum(r.p_value, 4)})` : ''
            }${r.cohort ? ` · ${r.cohort}` : ''}${r.n != null ? ` n=${r.n}` : ''}`,
    }));
  }
  if (statisticalReceipts && typeof statisticalReceipts === 'object') {
    const entries = Object.entries(statisticalReceipts).filter(
      ([, v]) => v !== null && v !== undefined,
    );
    const priority = [];
    const rest = [];
    for (const [k, v] of entries) {
      const row = {
        key: k,
        text:
          typeof v === 'number' || typeof v === 'boolean' || typeof v === 'string'
            ? `${k}: ${typeof v === 'number' ? fmtNum(v) : String(v)}`
            : v && typeof v === 'object'
              ? `${k}: ${formatReceiptValue(v)}`
              : `${k}: ${String(v)}`,
      };
      if (PRIORITY_RECEIPT_KEYS.includes(k)) priority.push(row);
      else rest.push(row);
    }
    // Always keep all priority keys; cap non-priority to keep UI readable
    const cappedRest = rest.slice(0, Math.max(0, 8 - priority.length));
    return [...priority, ...cappedRest];
  }
  return [];
}

function RankedDrugTable({ drugs }) {
  if (!Array.isArray(drugs) || drugs.length === 0) return null;
  return (
    <Box sx={{ mt: 2, overflowX: 'auto' }}>
      <Typography variant="subtitle2" sx={{ color: '#e2e8f0', fontWeight: 700, mb: 1 }}>
        Ranked drugs (live Therapy Fit v4)
      </Typography>
      <Table size="small" sx={{ minWidth: 720, '& td, & th': { color: '#cbd5e1', borderColor: '#1e293b' } }}>
        <TableHead>
          <TableRow>
            <TableCell>#</TableCell>
            <TableCell>Drug</TableCell>
            <TableCell>Calibrated Prob</TableCell>
            <TableCell>OOF AUROC</TableCell>
            <TableCell>MoA</TableCell>
            <TableCell>Evidence</TableCell>
            <TableCell>Receipts</TableCell>
          </TableRow>
        </TableHead>
        <TableBody>
          {drugs.map((d, i) => {
            const drugLabel = d.drug_name || d.drug || d.name || '—';
            const receiptEntries = formatReceiptEntries(d.statistical_receipts);
            const badgeChips = [];
            if (d.door) badgeChips.push(String(d.door));
            if (d.fda_approved) badgeChips.push('FDA Approved');
            if (Array.isArray(d.evidence_badges)) {
              d.evidence_badges.filter(Boolean).forEach((b) => badgeChips.push(String(b)));
            }
            const evidenceSummary =
              typeof d.evidence_summary === 'string' ? d.evidence_summary : null;
            return (
              <TableRow key={drugLabel !== '—' ? drugLabel : i}>
                <TableCell>{d.rank ?? i + 1}</TableCell>
                <TableCell>
                  <Typography variant="body2" sx={{ fontWeight: 700 }}>{drugLabel}</Typography>
                  {d.drug_class && (
                    <Typography variant="caption" color="text.secondary">{d.drug_class}</Typography>
                  )}
                </TableCell>
                <TableCell>{fmtNum(d.calibrated_response_prob)}</TableCell>
                <TableCell>{fmtNum(d.oof_head_auroc)}</TableCell>
                <TableCell sx={{ maxWidth: 220 }}>
                  <Typography variant="caption">
                    {d.moa_description || d.moa || d.drug_class || '—'}
                  </Typography>
                </TableCell>
                <TableCell sx={{ maxWidth: 280 }}>
                  {evidenceSummary && (
                    <Typography variant="caption" display="block" sx={{ mb: 0.5, whiteSpace: 'normal' }}>
                      {evidenceSummary}
                    </Typography>
                  )}
                  <Stack direction="row" spacing={0.5} flexWrap="wrap" useFlexGap>
                    {!evidenceSummary && badgeChips.length === 0 && (
                      <Typography variant="caption">—</Typography>
                    )}
                    {badgeChips.slice(0, 4).map((b) => (
                      <Chip key={b} size="small" label={b} />
                    ))}
                  </Stack>
                </TableCell>
                <TableCell sx={{ maxWidth: 320 }} data-testid="drug-statistical-receipts">
                  {receiptEntries.length === 0 ? (
                    <Typography variant="caption">—</Typography>
                  ) : (
                    receiptEntries.map((r) => (
                      <Typography
                        key={r.key}
                        variant="caption"
                        display="block"
                        data-testid={`receipt-${r.key}`}
                        sx={{ wordBreak: 'break-word' }}
                      >
                        {r.text}
                      </Typography>
                    ))
                  )}
                </TableCell>
              </TableRow>
            );
          })}
        </TableBody>
      </Table>
    </Box>
  );
}

/**
 * Calls POST /api/v1/therapy-fit/score for the selected patient and renders the response
 * through DoorStateBlacklistPanel. No client-side scores are ever generated.
 * `onChart` lets the parent reuse the loaded chart (e.g. for trial matching).
 * `onResponse` / `onV4Loaded` fire with the TherapyFitV4Response (or null on patient change / failure).
 */
export default function TherapyFitV4Section({ patientId, onChart, onResponse, onV4Loaded }) {
  const [state, setState] = useState({ loading: false, error: null, warning: null, response: null, request: null });
  const [archetypeId, setArchetypeId] = useState(null);
  // Keep parent callbacks out of the score effect deps to avoid re-fetch loops.
  const onChartRef = useRef(onChart);
  const onResponseRef = useRef(onResponse);
  const onV4LoadedRef = useRef(onV4Loaded);
  onChartRef.current = onChart;
  onResponseRef.current = onResponse;
  onV4LoadedRef.current = onV4Loaded;

  const emit = useCallback((data) => {
    onResponseRef.current?.(data);
    onV4LoadedRef.current?.(data);
  }, []);

  const scoreRequest = useCallback(async (request, warning = null) => {
    try {
      const response = await scoreTherapyFitV4(request);
      emit(response);
      setState({ loading: false, error: null, warning, response, request });
    } catch (e) {
      emit(null);
      setState({ loading: false, error: e.message, warning, response: null, request });
    }
  }, [emit]);

  const run = useCallback(async () => {
    if (!patientId) return;
    setArchetypeId(null);
    emit(null);
    setState({ loading: true, error: null, warning: null, response: null, request: null });
    let chart = null;
    let warning = null;
    try {
      chart = await fetchPatientChart(patientId);
      onChartRef.current?.(chart);
    } catch (e) {
      warning = `Chart unavailable (${e.message}); scoring by patient_id only.`;
      onChartRef.current?.(null);
    }
    const request = chart
      ? buildTherapyFitV4Request(chart, patientId)
      : {
          patient_id: patientId,
          cancer_type: 'hgsoc',
          stage: 'unknown',
          tier1_dna: { mutations: [], hrd_score: null, tmb_score: null, msi_status: 'Unknown' },
          tier2_rna: {},
          tier3_kinetics: { kelim_k: null },
        };
    await scoreRequest(request, warning);
  }, [patientId, emit, scoreRequest]);

  const runArchetype = useCallback(async (id) => {
    const preset = TERMINAL_U1_ARCHETYPE_PRESETS[id];
    if (!preset) return;
    setArchetypeId(id);
    emit(null);
    setState({ loading: true, error: null, warning: null, response: null, request: null });
    const request = {
      patient_id: patientId || `archetype-${id}`,
      cancer_type: preset.cancer_type,
      stage: preset.stage,
      tier1_dna: { ...(preset.tier1_dna || {}) },
      tier2_rna: { ...(preset.tier2_rna || {}) },
      tier3_kinetics: { ...(preset.tier3_kinetics || { kelim_k: null }) },
    };
    await scoreRequest(request, `Archetype simulation: ${preset.label}`);
  }, [patientId, emit, scoreRequest]);

  useEffect(() => {
    run();
  }, [run]);

  const { loading, error, warning, response } = state;
  const archetypeKeys = ['1a', '1b', '2a', '2b', '3', '4'].filter(
    (id) => TERMINAL_U1_ARCHETYPE_PRESETS[id],
  );

  return (
    <Box>
      <Stack direction="row" alignItems="center" justifyContent="space-between" sx={{ mb: 1.5 }}>
        <Typography variant="h6" sx={{ color: '#e2e8f0', fontWeight: 700 }}>
          Therapy Fit v4 score
        </Typography>
        <Button size="small" variant="outlined" onClick={run} disabled={loading}>
          {loading ? 'Scoring…' : 'Re-run'}
        </Button>
      </Stack>

      <Box data-testid="terminal-u1-archetype-selector" sx={{ mb: 1.5 }}>
        <Typography variant="caption" sx={{ color: '#94a3b8', display: 'block', mb: 0.75 }}>
          TERMINAL U1 archetype simulation (optional)
        </Typography>
        <ToggleButtonGroup
          exclusive
          size="small"
          value={archetypeId}
          onChange={(_, v) => {
            if (v == null) {
              run();
              return;
            }
            runArchetype(v);
          }}
          aria-label="TERMINAL U1 archetype"
          sx={{
            flexWrap: 'wrap',
            '& .MuiToggleButton-root': {
              color: '#cbd5e1',
              borderColor: '#334155',
              textTransform: 'none',
              px: 1.25,
            },
          }}
        >
          {archetypeKeys.map((id) => (
            <ToggleButton key={id} value={id} aria-label={TERMINAL_U1_ARCHETYPE_PRESETS[id].label}>
              {id}
            </ToggleButton>
          ))}
        </ToggleButtonGroup>
        {archetypeId && TERMINAL_U1_ARCHETYPE_PRESETS[archetypeId] && (
          <Typography variant="caption" sx={{ color: '#94a3b8', display: 'block', mt: 0.75 }}>
            {TERMINAL_U1_ARCHETYPE_PRESETS[archetypeId].label}
          </Typography>
        )}
      </Box>

      {warning && <Alert severity="warning" sx={{ mb: 1.5 }}>{warning}</Alert>}
      {loading && (
        <Box sx={{ display: 'flex', justifyContent: 'center', p: 3 }}>
          <CircularProgress size={32} />
        </Box>
      )}
      {error && (
        <Alert severity="error" sx={{ mb: 1.5 }}>
          Therapy Fit v4 scoring failed: {error}
        </Alert>
      )}
      {response && (
        <>
          <TierCompletenessChips tierCompleteness={response.tier_completeness} />
          <ReceiptStrip response={response} />
          <DoorStateBlacklistPanel bundle={response} />
          <RankedDrugTable drugs={response.ranked_drugs} />
          {!response.ranked_drugs?.length && !response.blacklisted_drugs?.length && (
            <Alert severity="info" sx={{ mt: 1.5 }}>
              The scorer returned no ranked drugs for this patient.
            </Alert>
          )}
        </>
      )}
    </Box>
  );
}
