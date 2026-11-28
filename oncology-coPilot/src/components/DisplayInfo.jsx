import React, { useCallback, useEffect, useState } from 'react';
import { Link as RouterLink, useNavigate } from 'react-router-dom';
import {
  Alert,
  Box,
  Button,
  Chip,
  CircularProgress,
  Paper,
  Stack,
  Typography,
} from '@mui/material';
import { fetchPatientRoster, PRIORITY_COLOR } from '../lib/patientApi';

const isUrgent = (p) => {
  const pr = String(p.priority || '').toLowerCase();
  return pr === 'high' || pr === 'urgent' || pr === 'critical' || Boolean(p.triageAlert);
};

/**
 * Clinician home: live roster + population triage. Counts are derived only from
 * what /api/patients and /api/population/triage_list return.
 */
const DisplayInfo = () => {
  const navigate = useNavigate();
  const [state, setState] = useState({ loading: true, roster: [], triage: [], error: null, warning: null });

  const load = useCallback(async () => {
    setState((s) => ({ ...s, loading: true }));
    try {
      const r = await fetchPatientRoster();
      const warnings = [];
      if (r.patientsError) warnings.push(`/api/patients: ${r.patientsError.message}`);
      if (r.triageError) warnings.push(`/api/population/triage_list: ${r.triageError.message}`);
      setState({
        loading: false,
        roster: r.roster,
        triage: r.triage,
        error: r.error ? r.error.message : null,
        warning: !r.error && warnings.length ? warnings.join(' | ') : null,
      });
    } catch (e) {
      setState({ loading: false, roster: [], triage: [], error: e.message, warning: null });
    }
  }, []);

  useEffect(() => {
    load();
  }, [load]);

  const { loading, roster, triage, error, warning } = state;
  const urgent = roster.filter(isUrgent);
  const attention = (triage.length ? triage : urgent).slice(0, 8);

  return (
    <Box sx={{ width: '100%', mt: 2 }}>
      <Stack direction="row" justifyContent="space-between" alignItems="center" sx={{ mb: 2 }} flexWrap="wrap" useFlexGap spacing={1}>
        <Typography variant="h5" sx={{ fontWeight: 700 }}>Clinic overview</Typography>
        <Stack direction="row" spacing={1}>
          <Button component={RouterLink} to="/medical-records" variant="contained">Open EMR roster</Button>
          <Button component={RouterLink} to="/hospital/tumor-board" variant="outlined">Molecular Tumor Board</Button>
        </Stack>
      </Stack>

      {loading && <CircularProgress size={28} />}
      {error && (
        <Alert severity="error" action={<Button color="inherit" size="small" onClick={load}>Retry</Button>} sx={{ mb: 2 }}>
          Could not load patients: {error}
        </Alert>
      )}
      {warning && <Alert severity="warning" sx={{ mb: 2 }}>{warning}</Alert>}

      {!loading && !error && (
        <>
          <Stack direction={{ xs: 'column', sm: 'row' }} spacing={2} sx={{ mb: 3 }}>
            <Paper variant="outlined" sx={{ p: 2, flex: 1 }}>
              <Typography variant="caption" color="text.secondary">Patients on roster</Typography>
              <Typography variant="h4">{roster.length}</Typography>
            </Paper>
            <Paper variant="outlined" sx={{ p: 2, flex: 1 }}>
              <Typography variant="caption" color="text.secondary">High priority / flagged</Typography>
              <Typography variant="h4">{urgent.length}</Typography>
            </Paper>
            <Paper variant="outlined" sx={{ p: 2, flex: 1 }}>
              <Typography variant="caption" color="text.secondary">Population triage entries</Typography>
              <Typography variant="h4">{triage.length}</Typography>
            </Paper>
          </Stack>

          <Typography variant="h6" sx={{ mb: 1 }}>Triage queue</Typography>
          {attention.length === 0 && <Alert severity="info">No triage alerts returned.</Alert>}
          <Stack spacing={1}>
            {attention.map((p) => (
              <Paper
                key={p.id}
                variant="outlined"
                sx={{ p: 1.5, cursor: 'pointer', '&:hover': { borderColor: 'primary.main' } }}
                onClick={() => navigate(`/medical-records/${encodeURIComponent(p.id)}`)}
              >
                <Stack direction="row" spacing={1} alignItems="center" flexWrap="wrap" useFlexGap>
                  <Typography sx={{ fontWeight: 600 }}>{p.name || p.id}</Typography>
                  <Typography variant="caption" color="text.secondary">{p.id}</Typography>
                  {p.cancerType && <Chip size="small" label={p.cancerType} />}
                  {p.stage && <Chip size="small" variant="outlined" label={`Stage ${p.stage}`} />}
                  {p.priority && <Chip size="small" color={PRIORITY_COLOR(p.priority)} label={p.priority} />}
                  {p.triageAlert && <Typography variant="body2" color="text.secondary">{String(p.triageAlert)}</Typography>}
                  <Box sx={{ flexGrow: 1 }} />
                  <Button size="small" component={RouterLink} to={`/hospital/tumor-board/${encodeURIComponent(p.id)}`} onClick={(e) => e.stopPropagation()}>
                    Tumor board
                  </Button>
                </Stack>
              </Paper>
            ))}
          </Stack>
        </>
      )}
    </Box>
  );
};

export default DisplayInfo;
