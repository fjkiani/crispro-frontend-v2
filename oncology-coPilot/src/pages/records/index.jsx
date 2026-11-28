import React, { useCallback, useEffect, useMemo, useState } from 'react';
import { useNavigate } from 'react-router-dom';
import {
  Alert,
  Box,
  Button,
  Card,
  CardActionArea,
  CardContent,
  Chip,
  CircularProgress,
  Dialog,
  DialogActions,
  DialogContent,
  DialogTitle,
  Stack,
  TextField,
  Typography,
} from '@mui/material';
import { IconCirclePlus } from '@tabler/icons-react';
import {
  PRIORITY_COLOR,
  createPatient,
  fetchPatientRoster,
} from '../../lib/patientApi';

function CreatePatientDialog({ open, onClose, onCreate, busy, error }) {
  const [form, setForm] = useState({ fullName: '', cancerType: '', stage: '', mrn: '' });
  const set = (k) => (e) => setForm((f) => ({ ...f, [k]: e.target.value }));
  const canSubmit = form.fullName.trim().length > 0 && !busy;

  return (
    <Dialog open={open} onClose={busy ? undefined : onClose} fullWidth maxWidth="sm">
      <DialogTitle>New patient</DialogTitle>
      <DialogContent>
        <Stack spacing={2} sx={{ mt: 1 }}>
          {error && <Alert severity="error">{error}</Alert>}
          <TextField label="Full name" value={form.fullName} onChange={set('fullName')} required autoFocus />
          <TextField label="MRN (optional)" value={form.mrn} onChange={set('mrn')} />
          <TextField label="Cancer type / disease" value={form.cancerType} onChange={set('cancerType')} placeholder="e.g. ovarian_cancer_hgs" />
          <TextField label="Stage" value={form.stage} onChange={set('stage')} placeholder="e.g. IVB" />
        </Stack>
      </DialogContent>
      <DialogActions>
        <Button onClick={onClose} disabled={busy}>Cancel</Button>
        <Button
          variant="contained"
          disabled={!canSubmit}
          onClick={() => onCreate({
            fullName: form.fullName.trim(),
            cancerType: form.cancerType.trim(),
            stage: form.stage.trim(),
            mrn: form.mrn.trim(),
          })}
        >
          {busy ? 'Creating…' : 'Create patient'}
        </Button>
      </DialogActions>
    </Dialog>
  );
}

const Index = () => {
  const navigate = useNavigate();
  const [roster, setRoster] = useState([]);
  const [loading, setLoading] = useState(true);
  const [error, setError] = useState(null);
  const [warning, setWarning] = useState(null);
  const [dialogOpen, setDialogOpen] = useState(false);
  const [creating, setCreating] = useState(false);
  const [createError, setCreateError] = useState(null);

  const load = useCallback(async () => {
    setLoading(true);
    setError(null);
    setWarning(null);
    const result = await fetchPatientRoster();
    setRoster(result.roster);
    if (result.error) {
      setError(`Could not load patients: ${result.error.message}`);
    } else if (result.patientsError) {
      setWarning(`/api/patients unavailable (${result.patientsError.message}); showing population triage list.`);
    }
    setLoading(false);
  }, []);

  useEffect(() => {
    load();
  }, [load]);

  const handleCreate = async (values) => {
    setCreating(true);
    setCreateError(null);
    try {
      const { id } = await createPatient(values);
      setDialogOpen(false);
      navigate(`/medical-records/${encodeURIComponent(id)}`);
    } catch (e) {
      setCreateError(e.message);
    } finally {
      setCreating(false);
    }
  };

  const sorted = useMemo(() => roster, [roster]);

  return (
    <Box sx={{ p: { xs: 1, md: 2 } }}>
      <Stack direction="row" alignItems="center" justifyContent="space-between" sx={{ mb: 2 }} flexWrap="wrap" gap={1}>
        <Box>
          <Typography variant="h5" sx={{ fontWeight: 700 }}>Doctor EMR Roster</Typography>
          <Typography variant="body2" color="text.secondary">
            Live patient roster. Select a patient to open the chart; launch the Molecular Tumor Board from the chart.
          </Typography>
        </Box>
        <Button
          variant="contained"
          startIcon={<IconCirclePlus size={18} />}
          onClick={() => { setCreateError(null); setDialogOpen(true); }}
        >
          New patient
        </Button>
      </Stack>

      {warning && <Alert severity="warning" sx={{ mb: 2 }}>{warning}</Alert>}
      {error && (
        <Alert severity="error" sx={{ mb: 2 }} action={<Button color="inherit" size="small" onClick={load}>Retry</Button>}>
          {error}
        </Alert>
      )}

      {loading ? (
        <Box sx={{ display: 'flex', justifyContent: 'center', p: 6 }}><CircularProgress /></Box>
      ) : sorted.length === 0 && !error ? (
        <Alert severity="info">No patients yet. Create one to start a chart.</Alert>
      ) : (
        <Box sx={{ display: 'grid', gap: 2, gridTemplateColumns: { xs: '1fr', sm: '1fr 1fr', lg: 'repeat(3, 1fr)' } }}>
          {sorted.map((p) => (
            <Card key={p.id} variant="outlined" sx={{ borderRadius: 2 }}>
              <CardActionArea onClick={() => navigate(`/medical-records/${encodeURIComponent(p.id)}`)}>
                <CardContent>
                  <Stack spacing={0.75}>
                    <Typography variant="h6" sx={{ fontWeight: 700 }}>{p.name}</Typography>
                    <Typography variant="caption" color="text.secondary">
                      {p.id}{p.mrn ? ` · MRN ${p.mrn}` : ''}
                    </Typography>
                    <Typography variant="body2">
                      {p.cancerType || 'Disease not recorded'}
                    </Typography>
                    <Stack direction="row" spacing={1} flexWrap="wrap" useFlexGap>
                      {p.stage && <Chip size="small" label={`Stage ${p.stage}`} />}
                      {p.priority && <Chip size="small" color={PRIORITY_COLOR(p.priority)} label={`Priority: ${p.priority}`} />}
                      {p.triageAlert && <Chip size="small" color="warning" variant="outlined" label={String(p.triageAlert)} />}
                    </Stack>
                  </Stack>
                </CardContent>
              </CardActionArea>
            </Card>
          ))}
        </Box>
      )}

      <CreatePatientDialog
        open={dialogOpen}
        onClose={() => setDialogOpen(false)}
        onCreate={handleCreate}
        busy={creating}
        error={createError}
      />
    </Box>
  );
};

export default Index;
