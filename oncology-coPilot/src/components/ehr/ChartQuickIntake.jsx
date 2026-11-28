import React, { useState } from 'react';
import {
  Alert,
  Box,
  Button,
  Card,
  CardContent,
  Collapse,
  MenuItem,
  Stack,
  TextField,
  Typography,
} from '@mui/material';
import { apiPost, apiPut } from '../../lib/patientApi';

/**
 * Chart-level tumor quick intake. Posts to /api/tumor/quick_intake and persists the
 * returned tumor_context onto the patient. Blank biomarker fields are sent as null
 * (never 0) so unmeasured values stay unmeasured.
 */
const toNumberOrNull = (v) => {
  if (v === '' || v === null || v === undefined) return null;
  const n = Number(v);
  return Number.isFinite(n) ? n : null;
};

function parseMutations(text) {
  return String(text || '')
    .split('\n')
    .map((l) => l.trim())
    .filter(Boolean)
    .map((line) => {
      const [gene, hgvs] = line.split(/\s+/, 2);
      return { gene: gene.toUpperCase(), ...(hgvs ? { hgvs_p: hgvs } : {}) };
    });
}

export default function ChartQuickIntake({ patientId, defaultCancerType = '', defaultStage = '', onSaved }) {
  const [open, setOpen] = useState(false);
  const [form, setForm] = useState({
    cancer_type: defaultCancerType || '',
    stage: defaultStage || '',
    tmb: '',
    msi_status: '',
    hrd_score: '',
    mutations: '',
  });
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState(null);
  const [ok, setOk] = useState(null);

  const set = (k) => (e) => setForm((f) => ({ ...f, [k]: e.target.value }));

  const persist = async (tumorContext) => {
    const payload = {
      patient_id: patientId,
      cancer_type: form.cancer_type || undefined,
      stage: form.stage || undefined,
      tumor_context: tumorContext,
    };
    try {
      return await apiPut(`/api/patients/${encodeURIComponent(patientId)}`, payload);
    } catch (putErr) {
      try {
        return await apiPost('/api/patients', payload);
      } catch (postErr) {
        throw new Error(`Could not save tumor context (${putErr.message}; ${postErr.message})`);
      }
    }
  };

  const submit = async (e) => {
    e.preventDefault();
    setBusy(true);
    setError(null);
    setOk(null);
    try {
      const intake = await apiPost('/api/tumor/quick_intake', {
        cancer_type: form.cancer_type,
        stage: form.stage || null,
        tmb: toNumberOrNull(form.tmb),
        msi_status: form.msi_status || null,
        hrd_score: toNumberOrNull(form.hrd_score),
        somatic_mutations: parseMutations(form.mutations),
      });
      const tumorContext = intake?.tumor_context;
      if (!tumorContext) throw new Error('Quick intake returned no tumor_context.');
      await persist(tumorContext);
      setOk('Tumor context saved to the chart.');
      onSaved?.(tumorContext);
    } catch (err) {
      setError(err.message);
    } finally {
      setBusy(false);
    }
  };

  return (
    <Card variant="outlined" sx={{ mb: 3, borderRadius: 2 }}>
      <CardContent>
        <Stack direction="row" justifyContent="space-between" alignItems="center">
          <Box>
            <Typography variant="h6" sx={{ fontWeight: 700 }}>Tumor Quick Intake</Typography>
            <Typography variant="body2" color="text.secondary">
              Add what is known. Blank biomarkers stay UNMEASURED; they are never treated as 0.
            </Typography>
          </Box>
          <Button variant={open ? 'text' : 'outlined'} onClick={() => setOpen((o) => !o)}>
            {open ? 'Close' : 'Open'}
          </Button>
        </Stack>
        <Collapse in={open} unmountOnExit>
          <Box component="form" onSubmit={submit} sx={{ mt: 2 }}>
            <Stack spacing={2}>
              {error && <Alert severity="error">{error}</Alert>}
              {ok && <Alert severity="success">{ok}</Alert>}
              <TextField label="Cancer type" required value={form.cancer_type} onChange={set('cancer_type')} placeholder="e.g. ovarian_hgs" />
              <TextField label="Stage" value={form.stage} onChange={set('stage')} />
              <Stack direction={{ xs: 'column', sm: 'row' }} spacing={2}>
                <TextField label="TMB (mut/Mb)" type="number" value={form.tmb} onChange={set('tmb')} fullWidth />
                <TextField label="HRD score" type="number" value={form.hrd_score} onChange={set('hrd_score')} fullWidth />
                <TextField select label="MSI status" value={form.msi_status} onChange={set('msi_status')} fullWidth>
                  <MenuItem value="">Unmeasured</MenuItem>
                  <MenuItem value="MSS">MSS</MenuItem>
                  <MenuItem value="MSI-High">MSI-High</MenuItem>
                </TextField>
              </Stack>
              <TextField
                label="Somatic mutations (one per line: GENE hgvs_p)"
                multiline
                minRows={3}
                value={form.mutations}
                onChange={set('mutations')}
                placeholder={'TP53 R175H\nPIK3CA E545K'}
              />
              <Box>
                <Button type="submit" variant="contained" disabled={busy || !form.cancer_type.trim()}>
                  {busy ? 'Saving…' : 'Run quick intake & save'}
                </Button>
              </Box>
            </Stack>
          </Box>
        </Collapse>
      </CardContent>
    </Card>
  );
}
