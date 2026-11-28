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
  Typography,
} from '@mui/material';
import ExpandMoreIcon from '@mui/icons-material/ExpandMore';
import DoorStateBlacklistPanel from './DoorStateBlacklistPanel';
import {
  buildTherapyFitV4Request,
  fetchPatientChart,
  scoreTherapyFitV4,
} from '../../lib/patientApi';

function fmtNum(v, digits = 3) {
  if (v === null || v === undefined || v === '') return '—';
  const n = Number(v);
  return Number.isFinite(n) ? n.toFixed(digits) : String(v);
}

function TierCompletenessChips({ tierCompleteness }) {
  const tc = tierCompleteness || {};
  const rows = [
    ['tier1_genomics', 'T1 Genomics'],
    ['tier2_rna', 'T2 RNA'],
    ['tier3_kinetics', 'T3 Kinetics'],
  ];
  return (
    <Stack direction="row" spacing={1} flexWrap="wrap" useFlexGap sx={{ mb: 1.5 }}>
      {rows.map(([key, label]) => {
        const ok = Boolean(tc[key]);
        return (
          <Chip
            key={key}
            size="small"
            label={`${label}: ${ok ? 'complete' : 'incomplete'}`}
            color={ok ? 'success' : 'warning'}
            variant={ok ? 'filled' : 'outlined'}
          />
        );
      })}
    </Stack>
  );
}

function ReceiptStrip({ response }) {
  const twoDoor = response?.two_door_arbiter_receipt;
  const bilinear = response?.bilinear_decoder_receipt;
  const locks = response?.artifact_locks || {};
  const sha = locks.decoder_artifact_sha256 || locks.decoder_sha256 || null;
  if (!twoDoor && !bilinear && !sha) return null;
  return (
    <Accordion
      disableGutters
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
          Clinical audit receipts (arbiter / decoder / artifact locks)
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
          {sha && (
            <Typography variant="caption" sx={{ fontFamily: 'monospace' }}>
              decoder_artifact_sha256: {String(sha).slice(0, 16)}…
            </Typography>
          )}
        </Stack>
      </AccordionDetails>
    </Accordion>
  );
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
            const receipts = Array.isArray(d.statistical_receipts) ? d.statistical_receipts : [];
            const badges = []
              .concat(d.evidence_summary || [])
              .concat(d.evidence_badges || [])
              .filter(Boolean);
            return (
              <TableRow key={d.drug || d.name || i}>
                <TableCell>{i + 1}</TableCell>
                <TableCell>
                  <Typography variant="body2" sx={{ fontWeight: 700 }}>{d.drug || d.name || '—'}</Typography>
                  {d.drug_class && (
                    <Typography variant="caption" color="text.secondary">{d.drug_class}</Typography>
                  )}
                </TableCell>
                <TableCell>{fmtNum(d.calibrated_response_prob)}</TableCell>
                <TableCell>{fmtNum(d.oof_head_auroc)}</TableCell>
                <TableCell sx={{ maxWidth: 220 }}>
                  <Typography variant="caption">{d.moa_description || d.moa || '—'}</Typography>
                </TableCell>
                <TableCell>
                  <Stack direction="row" spacing={0.5} flexWrap="wrap" useFlexGap>
                    {badges.length === 0 && <Typography variant="caption">—</Typography>}
                    {badges.slice(0, 4).map((b) => (
                      <Chip key={String(b)} size="small" label={typeof b === 'string' ? b : JSON.stringify(b)} />
                    ))}
                  </Stack>
                </TableCell>
                <TableCell sx={{ maxWidth: 260 }}>
                  {receipts.length === 0 ? (
                    <Typography variant="caption">—</Typography>
                  ) : (
                    receipts.slice(0, 3).map((r, ri) => (
                      <Typography key={ri} variant="caption" display="block">
                        {r.metric_name || 'metric'}: {fmtNum(r.metric_value)}
                        {r.p_value != null ? ` (p=${fmtNum(r.p_value, 4)})` : ''}
                        {r.cohort ? ` · ${r.cohort}` : ''}
                        {r.n != null ? ` n=${r.n}` : ''}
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

  const run = useCallback(async () => {
    if (!patientId) return;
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
    try {
      const response = await scoreTherapyFitV4(request);
      emit(response);
      setState({ loading: false, error: null, warning, response, request });
    } catch (e) {
      emit(null);
      setState({ loading: false, error: e.message, warning, response: null, request });
    }
  }, [patientId, emit]);

  useEffect(() => {
    run();
  }, [run]);

  const { loading, error, warning, response } = state;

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
