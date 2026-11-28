/**
 * Shared patient/roster API helpers for EMR roster, chart, triage overview and tumor board.
 * All endpoints use `${API_ROOT}/api/...` so an empty API_ROOT goes through the Vite proxy.
 *
 * No values are fabricated: fields the backend does not return stay null/undefined.
 */
import { API_ROOT } from './apiConfig';

export const DEFAULT_PATIENT_ID = 'PT-0041';

async function readJson(res) {
  const text = await res.text();
  if (!text) return null;
  try {
    return JSON.parse(text);
  } catch {
    return null;
  }
}

function errorFromBody(res, body) {
  const detail = body?.detail || body?.message || body?.error;
  const msg = typeof detail === 'string' ? detail : detail ? JSON.stringify(detail) : '';
  return new Error(msg || `HTTP ${res.status}`);
}

export async function apiGet(path, init = {}) {
  const res = await fetch(`${API_ROOT}${path}`, { ...init, headers: { Accept: 'application/json', ...(init.headers || {}) } });
  const body = await readJson(res);
  if (!res.ok) throw errorFromBody(res, body);
  return body;
}

export async function apiPost(path, payload, init = {}) {
  const res = await fetch(`${API_ROOT}${path}`, {
    method: 'POST',
    ...init,
    headers: { 'Content-Type': 'application/json', Accept: 'application/json', ...(init.headers || {}) },
    body: JSON.stringify(payload ?? {}),
  });
  const body = await readJson(res);
  if (!res.ok) throw errorFromBody(res, body);
  return body;
}

function firstDefined(...vals) {
  for (const v of vals) {
    if (v !== undefined && v !== null && v !== '') return v;
  }
  return null;
}

/** Normalize a patient / triage row from either /api/patients or /api/population/triage_list. */
export function normalizePatientRow(raw) {
  if (!raw || typeof raw !== 'object') return null;
  const id = firstDefined(raw.patient_id, raw.patientId, raw.id, raw.mrn);
  if (!id) return null;
  const demographics = raw.demographics || {};
  const diagnosis = raw.diagnosis || {};
  const demoName = `${demographics.first_name || ''} ${demographics.last_name || ''}`.trim();
  return {
    id: String(id),
    name: firstDefined(raw.full_name, raw.name, raw.patient_name, demographics.name, demoName, String(id)),
    mrn: firstDefined(raw.mrn),
    cancerType: firstDefined(raw.cancer_type, raw.disease, diagnosis.primary, raw.diagnosis_primary),
    stage: firstDefined(raw.stage, diagnosis.stage),
    triageAlert: firstDefined(raw.triage_alert, raw.alert, raw.triage_reason),
    priority: firstDefined(raw.priority, raw.triage_priority, raw.risk_level, raw.risk),
    raw,
  };
}

function unwrapList(body, keys) {
  if (Array.isArray(body)) return body;
  if (!body || typeof body !== 'object') return [];
  for (const k of keys) {
    if (Array.isArray(body[k])) return body[k];
  }
  return [];
}

export async function fetchPatientRoster() {
  let patients = [];
  let patientsError = null;
  try {
    const body = await apiGet('/api/patients');
    patients = unwrapList(body, ['patients', 'data']).map(normalizePatientRow).filter(Boolean);
  } catch (e) {
    patientsError = e;
  }

  let triage = [];
  let triageError = null;
  try {
    const body = await apiGet('/api/population/triage_list');
    triage = unwrapList(body, ['data', 'patients', 'triage']).map(normalizePatientRow).filter(Boolean);
  } catch (e) {
    triageError = e;
  }

  const byId = new Map();
  patients.forEach((p) => byId.set(p.id, p));
  triage.forEach((t) => {
    const existing = byId.get(t.id);
    if (!existing) {
      byId.set(t.id, t);
      return;
    }
    byId.set(t.id, {
      ...existing,
      triageAlert: existing.triageAlert ?? t.triageAlert,
      priority: existing.priority ?? t.priority,
    });
  });

  const roster = Array.from(byId.values());
  const error = roster.length === 0 ? patientsError || triageError : null;
  return { roster, triage, patientsError, triageError, error };
}

export async function createPatient({ fullName, cancerType, stage, mrn }) {
  const payload = {
    full_name: fullName,
    cancer_type: cancerType || undefined,
    disease: cancerType || undefined,
    stage: stage || undefined,
  };
  if (mrn) payload.mrn = mrn;
  const body = await apiPost('/api/patients', payload);
  const created = body?.patient || body?.data || body || {};
  const id = firstDefined(created.patient_id, created.id, body?.patient_id, body?.id);
  if (!id) throw new Error('Patient created but the server returned no patient_id.');
  return { id: String(id), body };
}

/** GET /api/patients/:id → { success, data } (chart) */
export async function fetchPatientChart(patientId) {
  const body = await apiGet(`/api/patients/${encodeURIComponent(patientId)}`);
  if (body && body.success === false) {
    throw new Error(body.message || body.error || 'Patient not found');
  }
  const data = body?.data || body?.patient || body;
  if (!data || typeof data !== 'object') throw new Error('Patient response is empty.');
  return { ...data, patientId: firstDefined(data.patient_id, data.id, patientId) };
}

export const PRIORITY_COLOR = (priority) => {
  const p = String(priority ?? '').toLowerCase();
  if (!p) return 'default';
  if (/(high|critical|urgent|red)/.test(p)) return 'error';
  if (/(med|moderate|amber|yellow)/.test(p)) return 'warning';
  if (/(low|green|routine)/.test(p)) return 'success';
  return 'default';
};

/**
 * Build a TherapyFitV4Request from a patient chart. If the chart carries a
 * `therapy_fit_v4_input` block it is used verbatim (with patient_id ensured).
 * Otherwise only fields actually present on the chart are mapped; nothing is invented
 * and null biomarkers stay null.
 */
export function buildTherapyFitV4Request(chart, patientId) {
  const pid = firstDefined(patientId, chart?.patientId, chart?.patient_id, chart?.id);
  if (chart?.therapy_fit_v4_input && typeof chart.therapy_fit_v4_input === 'object') {
    return { patient_id: pid, ...chart.therapy_fit_v4_input };
  }
  const tumor = chart?.tumor_context || {};
  const biomarkers = { ...(chart?.biomarkers || {}) };
  const pick = (key, ...alts) => {
    const v = firstDefined(biomarkers[key], ...alts.map((a) => tumor[a]));
    return v;
  };
  const mutations = chart?.mutations || tumor.somatic_mutations || [];
  const mapped = mutations
    .map((m) => ({
      gene: firstDefined(m.gene, m.hugo_gene_symbol),
      hgvs_p: firstDefined(m.hgvs_p, m.protein_change),
      variant_type: firstDefined(m.variant_type),
      chrom: firstDefined(m.chrom, m.chromosome),
      pos: firstDefined(m.pos, m.start_position),
      ref: firstDefined(m.ref, m.reference_allele),
      alt: firstDefined(m.alt, m.tumor_seq_allele2),
    }))
    .filter((m) => m.gene);
  return {
    patient_id: pid,
    disease: firstDefined(chart?.disease?.type, chart?.disease, chart?.cancer_type, chart?.diagnosis?.primary),
    stage: firstDefined(chart?.stage, chart?.diagnosis?.stage, chart?.disease?.stage),
    mutations: mapped,
    germline_variants: chart?.germline_variants || chart?.germline?.mutations || [],
    germline_status: firstDefined(chart?.germline_status, chart?.biomarkers?.germline_status),
    tumor_context: Object.keys(tumor).length ? tumor : null,
    biomarkers: {
      hrd_score: pick('hrd_score', 'hrd_score'),
      tmb: pick('tmb', 'tmb', 'tmb_score'),
      msi_status: pick('msi_status', 'msi_status'),
      kelim: pick('kelim', 'kelim'),
      ca125: firstDefined(biomarkers.ca125, chart?.labs?.ca125_value, chart?.ca125_value),
      pgx: firstDefined(biomarkers.pgx, chart?.pgx),
      rna_expression: firstDefined(chart?.rna_expression, tumor.rna_expression),
    },
  };
}

export async function scoreTherapyFitV4(request) {
  return apiPost('/api/v1/therapy-fit/score', request);
}

/** Trial match: primary endpoint, then RAG vector-search fallback. */
export async function matchTrials({ patientId, request, query }) {
  const payload = { patient_id: patientId, ...(request ? { patient_profile: request } : {}) };
  try {
    const body = await apiPost('/api/v1/trials/match_patient', payload);
    return { source: 'match_patient', trials: unwrapList(body, ['matches', 'trials', 'results', 'data']), raw: body };
  } catch (primaryErr) {
    const body = await apiPost('/api/rag/trials/vector-search', {
      query: query || request?.disease || '',
      patient_id: patientId,
      top_k: 10,
    }).catch((fallbackErr) => {
      throw new Error(`Trial match failed (${primaryErr.message}); fallback failed (${fallbackErr.message})`);
    });
    return { source: 'vector-search', trials: unwrapList(body, ['results', 'trials', 'matches', 'data']), raw: body };
  }
}

export async function saveTrialToWorkflow(trial, status = 'review_required') {
  return apiPost('/api/workflow/save', { trial, status });
}

export async function searchEvidence(query, patientId) {
  return apiPost('/api/rag/search', { query, patient_id: patientId, top_k: 8 });
}
