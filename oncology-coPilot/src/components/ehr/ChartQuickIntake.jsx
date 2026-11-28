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
  Tab,
  Tabs,
  TextField,
  Typography,
} from '@mui/material';
import {
  apiPost,
  apiPut,
  ingestTumorNgsReport,
  updatePatientProfile,
} from '../../lib/patientApi';

/**
 * Chart-level tumor intake with two modes:
 * Mode 1 — Quick Biomarker Intake (L0/L1) via POST /api/tumor/quick_intake
 * Mode 2 — Structured NGS / RNA / Kinetics ingest via POST /api/tumor/ingest_ngs
 * Blank biomarker fields are sent as null (never 0).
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

/** De-identified clinical fixture presets for Mode 2 (L2). */
export const NGS_FIXTURES = {
  ccne1_mesenchymal: {
    label: 'Load CCNE1-Amp + Mesenchymal RNA Fixture',
    report: {
      platform: 'FoundationOne_CDx',
      specimen: { cancer_type: 'ovarian_hgs', stage: 'IVB' },
      somatic_mutations: [
        { gene: 'TP53', hgvs_p: 'p.R175H', consequence: 'missense' },
        { gene: 'CCNE1', hgvs_p: 'amplification', consequence: 'amplification' },
      ],
      cna: [{ gene: 'CCNE1', type: 'amplification', copy_number: 8 }],
      biomarkers: { hrd_score: null, tmb: 4.2, msi_status: 'MSS' },
      expression: {
        program: 'mesenchymal',
        timepoint: 'post_nact',
        tcga_subtype: 'mesenchymal',
        door2_dormancy_score: 1.62,
        post_H_clean: 1.35,
        post_S_sen: 1.62,
        post_DDR: 0.14,
        z_SRC: 1.48,
        z_YES1: 1.12,
        z_VDR: 1.26,
        z_FOLR1: 1.65,
        markers: { CDKN1A: 'high', BCL2L1: 'high', CCNE1: 'high' },
      },
      ca125_history: [
        { cycle: 0, value: 1840, date: '2025-01-01' },
        { cycle: 1, value: 920, date: '2025-01-22' },
        { cycle: 2, value: 610, date: '2025-02-12' },
      ],
    },
  },
  brca1_reversion: {
    label: 'Load BRCA1 Cis-Reversion Fixture',
    report: {
      platform: 'FoundationOne_CDx',
      specimen: { cancer_type: 'ovarian_hgs', stage: 'IIIC' },
      somatic_mutations: [
        { gene: 'BRCA1', hgvs_p: 'p.E23fs', consequence: 'frameshift' },
        { gene: 'BRCA1', hgvs_p: 'p.E23fs_reversion', consequence: 'reversion' },
        { gene: 'TP53', hgvs_p: 'p.R248Q', consequence: 'missense' },
      ],
      biomarkers: { hrd_score: 18, tmb: 3.1, msi_status: 'MSS' },
      prior_therapies: ['olaparib'],
      ca125_history: [
        { cycle: 0, value: 420, date: '2025-03-01' },
        { cycle: 3, value: 680, date: '2025-05-01' },
      ],
    },
  },
  kras_dpyd_crc: {
    label: 'Load KRAS G12D + DPYD *2A CRC Fixture',
    report: {
      platform: 'FoundationOne_CDx',
      specimen: { cancer_type: 'colorectal', stage: 'IV' },
      somatic_mutations: [
        { gene: 'KRAS', hgvs_p: 'p.G12D', consequence: 'missense' },
        { gene: 'TP53', hgvs_p: 'p.R273H', consequence: 'missense' },
      ],
      biomarkers: { hrd_score: null, tmb: 8.5, msi_status: 'MSS' },
      germline_variants: [
        { gene: 'DPYD', variant: '*2A', hgvs_c: 'c.1905+1G>A', classification: 'pathogenic' },
      ],
    },
  },
};

function TabBody({ children, value, index }) {
  if (value !== index) return null;
  return <Box sx={{ pt: 2 }}>{children}</Box>;
}

export default function ChartQuickIntake({
  patientId,
  defaultCancerType = '',
  defaultStage = '',
  onSaved,
  onProfileUpdated,
}) {
  const [open, setOpen] = useState(false);
  const [mode, setMode] = useState(0);
  const [form, setForm] = useState({
    cancer_type: defaultCancerType || '',
    stage: defaultStage || '',
    tmb: '',
    msi_status: '',
    hrd_score: '',
    mutations: '',
  });
  const [ngsJson, setNgsJson] = useState('');
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState(null);
  const [ok, setOk] = useState(null);

  const set = (k) => (e) => setForm((f) => ({ ...f, [k]: e.target.value }));

  const persistTumor = async (tumorContext, ngsProvenance = null, extras = {}) => {
    const payload = {
      tumor_context: tumorContext,
      ...(ngsProvenance ? { ngs_provenance: ngsProvenance } : {}),
      cancer_type: form.cancer_type || undefined,
      stage: form.stage || undefined,
      ...extras,
    };
    try {
      return await updatePatientProfile(patientId, payload);
    } catch (putErr) {
      try {
        return await apiPut(`/api/patients/${encodeURIComponent(patientId)}`, {
          patient_id: patientId,
          ...payload,
        });
      } catch (put2) {
        try {
          return await apiPost('/api/patients', { patient_id: patientId, ...payload });
        } catch (postErr) {
          throw new Error(`Could not save tumor context (${putErr.message}; ${postErr.message})`);
        }
      }
    }
  };

  const submitQuick = async (e) => {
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
      const updated = await persistTumor(tumorContext);
      setOk('Tumor context saved to the chart (L0/L1 quick intake).');
      onSaved?.(tumorContext);
      onProfileUpdated?.(updated);
    } catch (err) {
      setError(err.message);
    } finally {
      setBusy(false);
    }
  };

  const loadFixture = (key) => {
    const fixture = NGS_FIXTURES[key];
    if (!fixture) return;
    setNgsJson(JSON.stringify(fixture.report, null, 2));
    if (fixture.report?.specimen?.cancer_type) {
      setForm((f) => ({
        ...f,
        cancer_type: fixture.report.specimen.cancer_type,
        stage: fixture.report.specimen.stage || f.stage,
      }));
    }
  };

  const onFile = async (e) => {
    const file = e.target.files?.[0];
    if (!file) return;
    try {
      const text = await file.text();
      JSON.parse(text); // validate
      setNgsJson(text);
      setError(null);
    } catch (err) {
      setError(`Invalid JSON file: ${err.message}`);
    }
  };

  const submitNgs = async (e) => {
    e.preventDefault();
    setBusy(true);
    setError(null);
    setOk(null);
    try {
      let reportPayload;
      try {
        reportPayload = JSON.parse(ngsJson);
      } catch (parseErr) {
        throw new Error(`NGS JSON parse failed: ${parseErr.message}`);
      }
      const ingested = await ingestTumorNgsReport({
        report_json: reportPayload,
        platform: reportPayload.platform || 'FoundationOne_CDx',
        report_source:
          reportPayload.report_source || reportPayload.platform || 'FoundationOne_CDx',
      });
      const tumorContext = ingested?.tumor_context;
      if (!tumorContext) throw new Error('NGS ingest returned no tumor_context.');
      const provenance = ingested?.provenance || null;
      const extras = {
        expression_data:
          provenance?.expression_data ||
          reportPayload.expression ||
          reportPayload.expression_data ||
          null,
        ca125_history:
          provenance?.ca125_history ||
          reportPayload.ca125_history ||
          null,
        germline_variants:
          provenance?.germline_variants ||
          reportPayload.germline_variants ||
          null,
      };
      const updated = await persistTumor(tumorContext, provenance, extras);
      setOk('L2 NGS / RNA / kinetics report ingested and saved to the chart.');
      onSaved?.(tumorContext);
      onProfileUpdated?.(updated);
    } catch (err) {
      setError(err.message);
    } finally {
      setBusy(false);
    }
  };

  return (
    <Card variant="outlined" sx={{ mb: 3, borderRadius: 2 }} data-testid="chart-quick-intake">
      <CardContent>
        <Stack direction="row" justifyContent="space-between" alignItems="center">
          <Box>
            <Typography variant="h6" sx={{ fontWeight: 700 }}>Tumor Intake (L0/L1 + L2)</Typography>
            <Typography variant="body2" color="text.secondary">
              Mode A: quick biomarkers. Mode B: structured NGS / RNA / kinetics JSON ingest.
              Blank biomarkers stay UNMEASURED.
            </Typography>
          </Box>
          <Button variant={open ? 'text' : 'outlined'} onClick={() => setOpen((o) => !o)}>
            {open ? 'Close' : 'Open'}
          </Button>
        </Stack>
        <Collapse in={open} unmountOnExit>
          <Tabs
            value={mode}
            onChange={(_, v) => setMode(v)}
            sx={{ mt: 2, borderBottom: 1, borderColor: 'divider' }}
          >
            <Tab label="Quick Biomarker Intake (L0/L1)" />
            <Tab label="Structured NGS / RNA / Kinetics (L2)" />
          </Tabs>

          <TabBody value={mode} index={0}>
            <Box component="form" onSubmit={submitQuick}>
              <Stack spacing={2}>
                {error && mode === 0 && <Alert severity="error">{error}</Alert>}
                {ok && mode === 0 && <Alert severity="success">{ok}</Alert>}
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
          </TabBody>

          <TabBody value={mode} index={1}>
            <Box component="form" onSubmit={submitNgs}>
              <Stack spacing={2}>
                {error && mode === 1 && <Alert severity="error">{error}</Alert>}
                {ok && mode === 1 && <Alert severity="success">{ok}</Alert>}
                <Stack direction="row" spacing={1} flexWrap="wrap" useFlexGap>
                  {Object.entries(NGS_FIXTURES).map(([key, fx]) => (
                    <Button key={key} size="small" variant="outlined" type="button" onClick={() => loadFixture(key)}>
                      {fx.label}
                    </Button>
                  ))}
                </Stack>
                <Button component="label" size="small" variant="text">
                  Upload .json report
                  <input hidden type="file" accept=".json,application/json" onChange={onFile} />
                </Button>
                <TextField
                  label="NGS / RNA / kinetics JSON"
                  multiline
                  minRows={10}
                  value={ngsJson}
                  onChange={(e) => setNgsJson(e.target.value)}
                  placeholder='Paste Foundation/Tempus-style report JSON…'
                  inputProps={{ 'data-testid': 'ngs-json-input' }}
                />
                <Box>
                  <Button type="submit" variant="contained" disabled={busy || !ngsJson.trim()}>
                    {busy ? 'Ingesting…' : 'Ingest NGS & save to chart'}
                  </Button>
                </Box>
              </Stack>
            </Box>
          </TabBody>
        </Collapse>
      </CardContent>
    </Card>
  );
}
