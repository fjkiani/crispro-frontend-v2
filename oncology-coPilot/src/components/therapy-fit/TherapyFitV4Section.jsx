import React, { useCallback, useEffect, useState } from 'react';
import { Alert, Box, Button, CircularProgress, Stack, Typography } from '@mui/material';
import DoorStateBlacklistPanel from './DoorStateBlacklistPanel';
import {
  buildTherapyFitV4Request,
  fetchPatientChart,
  scoreTherapyFitV4,
} from '../../lib/patientApi';

/**
 * Calls POST /api/v1/therapy-fit/score for the selected patient and renders the response
 * through DoorStateBlacklistPanel. No client-side scores are ever generated.
 * `onChart` lets the parent reuse the loaded chart (e.g. for trial matching).
 * `onResponse` fires with the TherapyFitV4Response (or null on patient change / failure).
 */
export default function TherapyFitV4Section({ patientId, onChart, onResponse }) {
  const [state, setState] = useState({ loading: false, error: null, warning: null, response: null, request: null });

  const run = useCallback(async () => {
    if (!patientId) return;
    onResponse?.(null);
    setState({ loading: true, error: null, warning: null, response: null, request: null });
    let chart = null;
    let warning = null;
    try {
      chart = await fetchPatientChart(patientId);
      onChart?.(chart);
    } catch (e) {
      warning = `Chart unavailable (${e.message}); scoring by patient_id only.`;
      onChart?.(null);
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
      onResponse?.(response);
      setState({ loading: false, error: null, warning, response, request });
    } catch (e) {
      onResponse?.(null);
      setState({ loading: false, error: e.message, warning, response: null, request });
    }
  }, [patientId, onChart, onResponse]);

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
          <DoorStateBlacklistPanel bundle={response} />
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
