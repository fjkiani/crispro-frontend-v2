/**
 * Shared patient/roster API helpers for EMR roster, chart, triage overview and tumor board.
 * All endpoints use `${API_ROOT}/api/...` so an empty API_ROOT goes through the Vite proxy.
 *
 * No values are fabricated: fields the backend does not return stay null/undefined.
 * Null biomarkers are never coerced to 0.
 */
import { API_ROOT } from './apiConfig';

export const DEFAULT_PATIENT_ID = 'PT-0041';

const MSI_ALLOWED = new Set(['MSS', 'MSI-H', 'MSI-L', 'Unknown']);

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

export async function apiPut(path, payload, init = {}) {
  const res = await fetch(`${API_ROOT}${path}`, {
    method: 'PUT',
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

/** Normalize disease labels to TherapyFitV4Request.cancer_type enums. */
export function normalizeCancerType(raw) {
  const s = String(raw || '').trim().toLowerCase().replace(/[\s-]+/g, '_');
  if (!s) return 'hgsoc';
  if (/(^hgsoc$|ovarian_cancer_hgs|ovarian_hgs|high_grade_serous|ovarian)/.test(s)) return 'hgsoc';
  if (/(^crc$|colorectal|colon)/.test(s)) return 'crc';
  if (/breast|tnbc|her2/.test(s)) return 'breast';
  if (/lung|nsclc|sclc/.test(s)) return 'lung';
  if (/melanoma/.test(s)) return 'melanoma';
  if (/prostate/.test(s)) return 'prostate';
  if (/pancrea/.test(s)) return 'pancreatic';
  if (/myeloma|mm\b/.test(s)) return 'multiple_myeloma';
  return s;
}

function mutationToken(m) {
  if (!m) return null;
  if (typeof m === 'string') {
    const t = m.trim();
    return t || null;
  }
  const gene = firstDefined(m.gene, m.hugo_gene_symbol, m.symbol);
  if (!gene) return null;
  const hgvs = firstDefined(m.hgvs_p, m.protein_change, m.hgvs_c, m.hgvs, m.variant);
  return hgvs ? `${gene} ${hgvs}` : String(gene);
}

function collectMutationObjects(chart) {
  const lists = [
    chart?.mutations,
    chart?.tumor_context?.somatic_mutations,
    chart?.germline_variants,
    chart?.germline?.mutations,
    chart?.therapy_fit_v4_input?.tier1_dna?.mutations,
  ];
  const out = [];
  for (const list of lists) {
    if (!Array.isArray(list)) continue;
    for (const m of list) {
      if (m == null) continue;
      if (typeof m === 'string') {
        const gene = m.trim().split(/\s+/)[0];
        if (gene) out.push({ gene, hgvs_p: m.trim().slice(gene.length).trim() || undefined, _token: m.trim() });
        continue;
      }
      if (typeof m === 'object') out.push(m);
    }
  }
  return out;
}

function geneFlagsFromMutations(mutations) {
  const genes = new Set(
    mutations
      .map((m) => String(firstDefined(m.gene, m.hugo_gene_symbol, typeof m === 'string' ? m.split(/\s+/)[0] : '') || '').toUpperCase())
      .filter(Boolean),
  );
  const has = (...names) => names.some((n) => genes.has(n));
  const flags = {};
  if (has('TP53')) flags.tp53_mut = true;
  if (has('KRAS')) flags.kras_mut = true;
  if (has('BRAF')) flags.braf_mut = true;
  if (has('PIK3CA')) flags.pik3ca_mut = true;
  if (has('BRCA1')) flags.brca1_mut = true;
  if (has('BRCA2')) flags.brca2_mut = true;
  if (!has('BRCA1', 'BRCA2') && genes.size > 0) flags.brca_wt = true;
  return flags;
}

function normalizeMsi(raw) {
  if (raw === null || raw === undefined || raw === '') return null;
  const s = String(raw).trim();
  const upper = s.toUpperCase().replace(/\s+/g, '-');
  if (MSI_ALLOWED.has(s)) return s;
  if (MSI_ALLOWED.has(upper)) return upper;
  if (/^msi[_-]?h(igh)?$/i.test(s) || s.toLowerCase() === 'high') return 'MSI-H';
  if (/^msi[_-]?l(ow)?$/i.test(s) || s.toLowerCase() === 'low') return 'MSI-L';
  if (/^mss$/i.test(s) || s.toLowerCase() === 'stable') return 'MSS';
  if (/unknown/i.test(s)) return 'Unknown';
  return null;
}

function asNumberOrNull(v) {
  if (v === null || v === undefined || v === '') return null;
  const n = Number(v);
  return Number.isFinite(n) ? n : null;
}

function stringifyBiomarkerValue(v) {
  if (v === null || v === undefined || v === '') return null;
  return String(v);
}

/** TERMINAL U1 v2 mutation fields — copy only when present (never invent defaults). */
const TERMINAL_U1_MUTATION_OPTIONAL_KEYS = [
  'consequence',
  'classification',
  'clinical_significance',
  'zygosity',
  'loh',
  'vaf',
  'copy_number',
  'cna_type',
  'reversion',
  'is_reversion',
  'restores_reading_frame',
  'evo2_delta_nats',
  'total_delta_nats',
  'sae_layer26_focal_peak',
  'peak_sae',
  'calibrated_seq_percentile',
  'live_evo2',
  'delta_ll_rev_to_wt_nats',
];

function copyPresentFields(src, keys) {
  const out = {};
  if (!src || typeof src !== 'object') return out;
  for (const k of keys) {
    if (Object.prototype.hasOwnProperty.call(src, k) && src[k] !== undefined) {
      out[k] = src[k];
    }
  }
  return out;
}

/**
 * Six canonical TERMINAL U1 clinical archetypes for Tumor Board simulation.
 * Payloads preserve v2 dosage / zygosity / co-amplicon / reversion fields.
 */
export const TERMINAL_U1_ARCHETYPE_PRESETS = {
  '1a': {
    id: '1a',
    label: '1a · Biallelic MBD4 + TP53 + PDGFRA VUS (Patient AK)',
    cancer_type: 'hgsoc',
    stage: 'IVB',
    tier1_dna: {
      mutations: [
        {
          gene: 'MBD4',
          hgvs_p: 'p.K431Nfs*54',
          consequence: 'frameshift',
          classification: 'pathogenic',
          zygosity: 'homozygous',
          loh: true,
          vaf: 0.92,
        },
        {
          gene: 'TP53',
          hgvs_p: 'p.R175H',
          consequence: 'missense',
          classification: 'pathogenic',
          zygosity: 'heterozygous',
          loh: true,
          vaf: 0.68,
        },
        {
          gene: 'PDGFRA',
          hgvs_p: 'p.S755P',
          consequence: 'missense',
          classification: 'VUS',
          clinical_significance: 'uncertain_significance',
          zygosity: 'heterozygous',
          loh: false,
          vaf: 0.41,
          evo2_delta_nats: -0.12,
          sae_layer26_focal_peak: 0.08,
        },
      ],
      mbd4_lof: true,
      tumor_purity: 0.78,
      hrd_score: null,
      tmb_score: null,
      msi_status: 'MSS',
    },
    tier2_rna: {},
    tier3_kinetics: { kelim_k: null },
  },
  '1b': {
    id: '1b',
    label: '1b · Monoallelic MBD4 heterozygous carrier',
    cancer_type: 'hgsoc',
    stage: 'unknown',
    tier1_dna: {
      mutations: [
        {
          gene: 'MBD4',
          hgvs_p: 'p.K431Nfs*54',
          consequence: 'frameshift',
          classification: 'pathogenic',
          zygosity: 'heterozygous',
          loh: false,
          vaf: 0.47,
        },
      ],
      mbd4_lof: false,
      tumor_purity: 0.55,
      msi_status: 'Unknown',
    },
    tier2_rna: {},
    tier3_kinetics: { kelim_k: null },
  },
  '2a': {
    id: '2a',
    label: '2a · Biallelic BRCA1 p.E23Vfs*17 HRD',
    cancer_type: 'hgsoc',
    stage: 'III',
    tier1_dna: {
      mutations: [
        {
          gene: 'BRCA1',
          hgvs_p: 'p.E23Vfs*17',
          consequence: 'frameshift',
          classification: 'pathogenic',
          zygosity: 'homozygous',
          loh: true,
          vaf: 0.88,
        },
      ],
      brca1_mut: true,
      hrd_score: 58,
      tumor_purity: 0.72,
      msi_status: 'MSS',
    },
    tier2_rna: {},
    tier3_kinetics: { kelim_k: null },
  },
  '2b': {
    id: '2b',
    label: '2b · C-term polymorphic BRCA2 p.K3326*',
    cancer_type: 'hgsoc',
    stage: 'unknown',
    tier1_dna: {
      mutations: [
        {
          gene: 'BRCA2',
          hgvs_p: 'p.K3326*',
          consequence: 'stop_gained',
          classification: 'benign',
          clinical_significance: 'benign',
          zygosity: 'heterozygous',
          loh: false,
          vaf: 0.49,
        },
      ],
      brca2_mut: true,
      hrd_score: 12,
      tumor_purity: 0.60,
      msi_status: 'MSS',
    },
    tier2_rna: {},
    tier3_kinetics: { kelim_k: null },
  },
  '3': {
    id: '3',
    label: '3 · 19q12 co-amplicon CCNE1 + URI1 (2 Mb pooled)',
    cancer_type: 'hgsoc',
    stage: 'IV',
    tier1_dna: {
      mutations: [
        {
          gene: 'CCNE1',
          cna_type: 'amplification',
          copy_number: 8.5,
          consequence: 'amplification',
        },
        {
          gene: 'URI1',
          cna_type: 'amplification',
          copy_number: 8.2,
          consequence: 'amplification',
        },
      ],
      ccne1_amp: true,
      ccne1_cn: 8.5,
      cna: [
        { gene: 'CCNE1', copy_number: 8.5, cna_type: 'amplification' },
        { gene: 'URI1', copy_number: 8.2, cna_type: 'amplification' },
      ],
      tumor_purity: 0.70,
      msi_status: 'MSS',
    },
    tier2_rna: {},
    tier3_kinetics: { kelim_k: null },
  },
  '4': {
    id: '4',
    label: '4 · Post-PARP cis reading-frame reversion (BRCA1)',
    cancer_type: 'hgsoc',
    stage: 'IV',
    tier1_dna: {
      mutations: [
        {
          gene: 'BRCA1',
          hgvs_p: 'p.E23Vfs*17',
          consequence: 'frameshift',
          classification: 'pathogenic',
          zygosity: 'heterozygous',
          loh: true,
          vaf: 0.55,
        },
        {
          gene: 'BRCA1',
          hgvs_p: 'p.E23_V24delinsV',
          consequence: 'inframe_indel',
          classification: 'reversion',
          reversion: true,
          is_reversion: true,
          restores_reading_frame: true,
          zygosity: 'heterozygous',
          loh: false,
          vaf: 0.22,
          evo2_delta_nats: 0.05,
          delta_ll_rev_to_wt_nats: -0.4,
        },
      ],
      brca1_mut: true,
      hrd_score: 28,
      tumor_purity: 0.65,
      msi_status: 'MSS',
    },
    tier2_rna: {},
    tier3_kinetics: { kelim_k: null },
  },
};

/**
 * Always returns a valid TherapyFitV4Request:
 * { patient_id, cancer_type, stage, tier1_dna, tier2_rna, tier3_kinetics }
 * Overlays chart.tumor_context / mutations / biomarkers onto any existing therapy_fit_v4_input.
 * Never coerces null/undefined biomarkers to 0.
 * Preserves TERMINAL U1 v2 mutation + tier1_dna fields when present.
 */
export function buildTherapyFitV4Request(chart, patientId) {
  const pid = firstDefined(patientId, chart?.patientId, chart?.patient_id, chart?.id);
  const existing = chart?.therapy_fit_v4_input && typeof chart.therapy_fit_v4_input === 'object'
    ? chart.therapy_fit_v4_input
    : {};
  const tumor = chart?.tumor_context || {};
  const biomarkers = { ...(chart?.biomarkers || {}) };
  const mutationObjs = collectMutationObjects(chart);
  const mutationTokens = [];
  const seenTok = new Set();
  for (const m of mutationObjs) {
    const tok = m._token || mutationToken(m);
    if (!tok || seenTok.has(tok)) continue;
    seenTok.add(tok);
    mutationTokens.push(tok);
  }

  const existingTier1 = existing.tier1_dna && typeof existing.tier1_dna === 'object' ? { ...existing.tier1_dna } : {};
  const existingMuts = Array.isArray(existingTier1.mutations) ? existingTier1.mutations : [];
  // Prefer structured objects when available; preserve TERMINAL U1 v2 fields (no fabricated defaults).
  const structuredMuts = mutationObjs
    .filter((m) => typeof m === 'object' && !m._token)
    .map((m) => {
      const base = {
        gene: firstDefined(m.gene, m.hugo_gene_symbol),
        hgvs_p: firstDefined(m.hgvs_p, m.protein_change) || undefined,
        hgvs_c: firstDefined(m.hgvs_c) || undefined,
        variant_type: firstDefined(m.variant_type) || undefined,
        chrom: firstDefined(m.chrom, m.chromosome) || undefined,
        pos: firstDefined(m.pos, m.start_position) || undefined,
        ref: firstDefined(m.ref, m.reference_allele) || undefined,
        alt: firstDefined(m.alt, m.tumor_seq_allele2) || undefined,
      };
      Object.assign(base, copyPresentFields(m, TERMINAL_U1_MUTATION_OPTIONAL_KEYS));
      // Drop undefined core keys for a clean payload
      Object.keys(base).forEach((k) => {
        if (base[k] === undefined) delete base[k];
      });
      return base;
    })
    .filter((m) => m.gene);

  let mutations;
  if (structuredMuts.length > 0) {
    mutations = structuredMuts;
  } else if (mutationTokens.length > 0) {
    mutations = mutationTokens;
  } else {
    mutations = existingMuts;
  }

  const flags = geneFlagsFromMutations(
    structuredMuts.length > 0
      ? structuredMuts
      : mutationTokens.map((t) => ({ gene: String(t).split(/\s+/)[0] })),
  );

  const hrdScore = asNumberOrNull(
    firstDefined(tumor.hrd_score, biomarkers.hrd_score, biomarkers.HRD, existingTier1.hrd_score),
  );
  const tmbScore = asNumberOrNull(
    firstDefined(tumor.tmb_score, tumor.tmb, biomarkers.tmb_score, biomarkers.tmb, biomarkers.TMB, existingTier1.tmb_score),
  );
  const msiStatus = normalizeMsi(
    firstDefined(tumor.msi_status, biomarkers.msi_status, biomarkers.MSI, biomarkers.msi, existingTier1.msi_status),
  );

  const pgxSrc = firstDefined(biomarkers.pgx, chart?.pgx, existingTier1.pgx) || {};
  const dpyd = firstDefined(pgxSrc.dpyd, pgxSrc.DPYD, biomarkers.DPYD, biomarkers.dpyd);
  const ugt1a1 = firstDefined(pgxSrc.ugt1a1, pgxSrc.UGT1A1, biomarkers.UGT1A1, biomarkers.ugt1a1);
  const pgx = {};
  if (dpyd !== null && dpyd !== undefined && dpyd !== '') pgx.dpyd = String(dpyd);
  else if (Object.prototype.hasOwnProperty.call(pgxSrc, 'dpyd') && pgxSrc.dpyd == null) pgx.dpyd = null;
  if (ugt1a1 !== null && ugt1a1 !== undefined && ugt1a1 !== '') pgx.ugt1a1 = String(ugt1a1);
  else if (Object.prototype.hasOwnProperty.call(pgxSrc, 'ugt1a1') && pgxSrc.ugt1a1 == null) pgx.ugt1a1 = null;

  const tier1Extras = copyPresentFields(
    { ...existingTier1, ...tumor, ...biomarkers },
    [
      'tumor_purity',
      'seq_scores',
      's3_score',
      'ccne1_amp',
      'ccne1_cn',
      'mbd4_lof',
      'arid1a_lof',
      'pten_loss',
      'erbb2_amp_or_mut',
      'nras_mut',
      'cna',
    ],
  );
  // Prefer explicit chart/tumor values over stale existing when present
  for (const k of Object.keys(tier1Extras)) {
    const preferred = firstDefined(tumor[k], biomarkers[k], existingTier1[k]);
    if (preferred !== null && preferred !== undefined) tier1Extras[k] = preferred;
  }

  const tier1_dna = {
    ...existingTier1,
    ...tier1Extras,
    mutations,
    hrd_score: hrdScore,
    tmb_score: tmbScore,
    msi_status: msiStatus || existingTier1.msi_status || 'Unknown',
    ...flags,
  };
  if (Object.keys(pgx).length > 0 || existingTier1.pgx) {
    tier1_dna.pgx = { ...(existingTier1.pgx || {}), ...pgx };
  }

  const existingTier2 = existing.tier2_rna && typeof existing.tier2_rna === 'object' ? { ...existing.tier2_rna } : {};
  const rna = firstDefined(chart?.rna_expression, tumor.rna_expression, biomarkers.rna_expression);
  const tier2_rna = { ...existingTier2 };
  if (rna !== null && rna !== undefined) {
    if (typeof rna === 'object') Object.assign(tier2_rna, rna);
    else tier2_rna.expression = rna;
  }

  const existingTier3 = existing.tier3_kinetics && typeof existing.tier3_kinetics === 'object'
    ? { ...existing.tier3_kinetics }
    : {};
  const kelim = asNumberOrNull(
    firstDefined(biomarkers.kelim, biomarkers.KELIM, tumor.kelim, existingTier3.kelim_k),
  );
  const ca125Series = firstDefined(chart?.ca125_history, biomarkers.ca125_history, existingTier3.ca125_series);
  const tier3_kinetics = { ...existingTier3 };
  if (kelim !== null) tier3_kinetics.kelim_k = kelim;
  else if (!Object.prototype.hasOwnProperty.call(tier3_kinetics, 'kelim_k')) tier3_kinetics.kelim_k = null;
  if (Array.isArray(ca125Series)) tier3_kinetics.ca125_series = ca125Series;

  const cancerType = normalizeCancerType(
    firstDefined(
      existing.cancer_type,
      chart?.cancer_type,
      chart?.therapy_fit_v4_input?.cancer_type,
      chart?.diagnosis?.primary,
      chart?.disease?.type,
      chart?.disease,
    ),
  );
  const stage = String(
    firstDefined(existing.stage, chart?.stage, chart?.diagnosis?.stage, chart?.disease?.stage, 'unknown') || 'unknown',
  );

  return {
    patient_id: pid,
    cancer_type: cancerType,
    stage,
    tier1_dna,
    tier2_rna,
    tier3_kinetics,
  };
}

export async function scoreTherapyFitV4(request) {
  return apiPost('/api/v1/therapy-fit/score', request);
}

/**
 * Build MatchPatientRequest for POST /api/v1/trials/match_patient.
 * mutations: string tokens like "GENE hgvs"; biomarkers: Record<string,string> (omit nulls).
 */
export function buildMatchPatientRequest(chart, { topK = 10 } = {}) {
  const mutationObjs = collectMutationObjects(chart);
  const mutations = [];
  const seen = new Set();
  for (const m of mutationObjs) {
    const tok = m._token || mutationToken(m);
    if (!tok || seen.has(tok)) continue;
    seen.add(tok);
    mutations.push(tok);
  }

  const tumor = chart?.tumor_context || {};
  const bio = chart?.biomarkers || {};
  const tier1 = chart?.therapy_fit_v4_input?.tier1_dna || {};
  const biomarkers = {};
  const setBio = (key, ...vals) => {
    const v = firstDefined(...vals);
    const s = stringifyBiomarkerValue(v);
    if (s !== null) biomarkers[key] = s;
  };
  setBio('MSI', bio.MSI, bio.msi_status, bio.msi, tumor.msi_status, tier1.msi_status);
  setBio('HRD', bio.HRD, bio.hrd_score, tumor.hrd_score, tier1.hrd_score);
  setBio('TMB', bio.TMB, bio.tmb, bio.tmb_score, tumor.tmb, tumor.tmb_score, tier1.tmb_score);
  setBio('PD_L1', bio.PD_L1, bio.pd_l1, bio.pdl1, tumor.pd_l1?.cps, tumor.pd_l1);
  setBio('DPYD', bio.DPYD, bio.dpyd, bio.pgx?.dpyd, chart?.pgx?.dpyd, tier1.pgx?.dpyd);
  setBio('KELIM', bio.KELIM, bio.kelim, tumor.kelim);

  const cancer_type = normalizeCancerType(
    firstDefined(
      chart?.cancer_type,
      chart?.therapy_fit_v4_input?.cancer_type,
      chart?.diagnosis?.primary,
      chart?.disease?.type,
      chart?.disease,
    ),
  );

  return {
    mutations,
    biomarkers,
    cancer_type: cancer_type || null,
    top_k: topK,
    enable_sl: true,
  };
}

/** Normalize a trial row from match_patient or vector-search into a common shape. */
export function normalizeTrialMatch(row) {
  if (!row || typeof row !== 'object') return null;
  const nct_id = firstDefined(row.nct_id, row.trial_id, row.nctId, row.id);
  if (!nct_id && !row.title && !row.brief_title) return null;
  const match_score = row.match_score ?? null;
  const fit_score = row.fit_score ?? null;
  return {
    ...row,
    nct_id: nct_id || null,
    trial_id: row.trial_id ?? (nct_id || null),
    title: firstDefined(row.title, row.brief_title, nct_id) || null,
    match_score: match_score !== null && match_score !== undefined ? match_score : (fit_score ?? null),
    fit_score: fit_score ?? null,
    base_dot: row.base_dot ?? null,
    orthogonal_subgate_dot: row.orthogonal_subgate_dot ?? null,
    sl_corroborated: typeof row.sl_corroborated === 'boolean' ? row.sl_corroborated : null,
    status: firstDefined(row.status, row.overall_status),
    primary_moa: row.primary_moa ?? null,
    mechanism_rationale: row.mechanism_rationale ?? null,
    door_category: row.door_category ?? null,
  };
}

export function unwrapTrials(body) {
  const list = unwrapList(body, ['trials', 'matches', 'ranked', 'results', 'hits']);
  return list.map(normalizeTrialMatch).filter(Boolean);
}

/**
 * Derive a 7D [ddr,mapk,pi3k,vegf,her2,io,efflux] array ONLY from a backend patient_vector.
 * Returns null when the backend vector does not expose those axes — never invents heuristics.
 */
export function mechanismVector7dFromPatientVector(pv) {
  if (!pv) return null;
  if (Array.isArray(pv)) {
    if (pv.length >= 7) return pv.slice(0, 7).map((v) => (v == null ? null : Number(v)));
    return null;
  }
  if (typeof pv !== 'object') return null;
  const keys = ['ddr', 'mapk', 'pi3k', 'vegf', 'her2', 'io', 'efflux'];
  if (!keys.some((k) => Object.prototype.hasOwnProperty.call(pv, k))) return null;
  return keys.map((k) => {
    if (!Object.prototype.hasOwnProperty.call(pv, k) || pv[k] == null) return null;
    const n = Number(pv[k]);
    return Number.isFinite(n) ? n : null;
  });
}

function mergeTrialLists(vectorRows, matchRows, topK) {
  const byId = new Map();
  for (const t of vectorRows || []) {
    const id = t.nct_id || t.trial_id;
    if (!id) continue;
    byId.set(String(id), { ...t });
  }
  for (const t of matchRows || []) {
    const id = t.nct_id || t.trial_id;
    if (!id) continue;
    const key = String(id);
    const existing = byId.get(key);
    if (!existing) {
      byId.set(key, { ...t });
      continue;
    }
    byId.set(key, {
      ...existing,
      ...t,
      // Prefer vector-search numeric fields when present
      match_score: existing.match_score ?? t.match_score ?? t.fit_score ?? null,
      base_dot: existing.base_dot ?? t.base_dot ?? null,
      orthogonal_subgate_dot: existing.orthogonal_subgate_dot ?? t.orthogonal_subgate_dot ?? null,
      door_category: existing.door_category ?? t.door_category ?? null,
      // Enrich with match_patient SL / MoA fields
      sl_corroborated:
        typeof t.sl_corroborated === 'boolean'
          ? t.sl_corroborated
          : existing.sl_corroborated,
      fit_score: t.fit_score ?? existing.fit_score ?? null,
      mechanism_rationale: t.mechanism_rationale ?? existing.mechanism_rationale ?? null,
      primary_moa: t.primary_moa ?? existing.primary_moa ?? null,
    });
  }
  return Array.from(byId.values()).slice(0, topK);
}

/**
 * Trial match: POST /api/v1/trials/match_patient with MatchPatientRequest,
 * and/or POST /api/rag/trials/vector-search with patient_8d + candidate_drugs.
 * Returns { source, trials, raw, patient_vector }.
 */
export async function matchTrials({
  patientId,
  chart,
  therapyFitResponse,
  request, // legacy alias for chart-derived therapy-fit request (ignored for wire shape)
  query,
  topK = 10,
} = {}) {
  const sourceChart = chart || request || null;
  const matchReq = buildMatchPatientRequest(sourceChart || {}, { topK });
  if (!matchReq.cancer_type && query) {
    matchReq.cancer_type = normalizeCancerType(query);
  }

  const patient_8d = therapyFitResponse?.patient_8d_vector || null;
  const candidate_drugs = (therapyFitResponse?.ranked_drugs || [])
    .slice(0, 5)
    .map((d) => d?.drug_name || d?.drug || d?.name)
    .filter(Boolean);

  const canMatchPatient = matchReq.mutations.length > 0 || Object.keys(matchReq.biomarkers).length > 0;
  const canVectorSearch = Boolean(patient_8d) || candidate_drugs.length > 0 || Boolean(query) || Boolean(matchReq.cancer_type);

  let matchBody = null;
  let matchErr = null;
  let vectorBody = null;
  let vectorErr = null;

  if (canMatchPatient) {
    try {
      matchBody = await apiPost('/api/v1/trials/match_patient', matchReq);
    } catch (e) {
      matchErr = e;
    }
  }

  const shouldVector =
    canVectorSearch && (Boolean(patient_8d) || candidate_drugs.length > 0 || Boolean(query) || Boolean(matchErr) || !canMatchPatient);

  if (shouldVector) {
    const vectorPayload = {
      query: query || matchReq.cancer_type || 'cancer',
      top_k: topK,
    };
    if (patient_8d) vectorPayload.patient_8d = patient_8d;
    if (candidate_drugs.length) vectorPayload.candidate_drugs = candidate_drugs;
    if (matchReq.cancer_type) vectorPayload.disease = matchReq.cancer_type;
    try {
      vectorBody = await apiPost('/api/rag/trials/vector-search', vectorPayload);
    } catch (e) {
      vectorErr = e;
    }
  }

  const matchTrialsList = matchBody ? unwrapTrials(matchBody) : [];
  const vectorTrialsList = vectorBody ? unwrapTrials(vectorBody) : [];
  const patient_vector = matchBody?.patient_vector || null;

  if (matchBody && vectorBody) {
    return {
      source: 'match_patient+vector-search',
      trials: mergeTrialLists(vectorTrialsList, matchTrialsList, topK),
      raw: { match_patient: matchBody, vector_search: vectorBody },
      patient_vector,
    };
  }
  if (matchBody) {
    return { source: 'match_patient', trials: matchTrialsList, raw: matchBody, patient_vector };
  }
  if (vectorBody) {
    return { source: 'vector-search', trials: vectorTrialsList, raw: vectorBody, patient_vector: null };
  }

  const errMsg = [
    matchErr ? `match_patient: ${matchErr.message}` : null,
    vectorErr ? `vector-search: ${vectorErr.message}` : null,
    !canMatchPatient && !canVectorSearch ? 'No mutations/biomarkers/patient_8d/query available for trial match' : null,
  ]
    .filter(Boolean)
    .join('; ');
  throw new Error(errMsg || 'Trial match failed');
}

/**
 * POST /api/workflow/save with { trial: { nct_id, ... }, status }.
 * Accepts options as `{ column, status }` or a legacy status string.
 */
export async function saveTrialToWorkflow(trial, options = {}) {
  const opts = typeof options === 'string' ? { status: options } : (options || {});
  const status = opts.status || opts.column || 'review_required';
  const nct_id = firstDefined(trial?.nct_id, trial?.trial_id, trial?.nctId, trial?.id);
  const payloadTrial = { ...(trial || {}), nct_id: nct_id || trial?.nct_id };
  return apiPost('/api/workflow/save', { trial: payloadTrial, status });
}

/** Alias used by workbench UI — same roster as fetchPatientRoster(). */
export async function fetchPatients() {
  const { roster, error } = await fetchPatientRoster();
  if (error && (!roster || roster.length === 0)) throw error;
  return roster;
}

/** Persist chart fields via PUT /api/patients/:id. */
export async function updatePatientProfile(patientId, payload) {
  return apiPut(`/api/patients/${encodeURIComponent(patientId)}`, {
    patient_id: patientId,
    ...(payload || {}),
  });
}

/**
 * Live Qdrant Cloud AACR / SL / trials evidence search.
 * Collection rules:
 * - aacr_2026_units → ingest_tier: "ALLOW"
 * - crispro_sl_pathway_units_v1 | crispro_trials_multivec_v2 → ingest_tier: null
 */
export async function searchAacrEvidence(payload = {}) {
  const query = String(payload.query || '').trim();
  if (!query) throw new Error('Evidence search requires a non-empty query.');
  const collection = payload.collection || 'aacr_2026_units';
  const top_k = payload.top_k ?? payload.topK ?? 5;
  let ingest_tier;
  if (
    Object.prototype.hasOwnProperty.call(payload, 'ingest_tier')
    && payload.ingest_tier !== undefined
  ) {
    ingest_tier = payload.ingest_tier;
  } else if (collection === 'aacr_2026_units') {
    ingest_tier = 'ALLOW';
  } else if (
    collection === 'crispro_sl_pathway_units_v1' ||
    collection === 'crispro_trials_multivec_v2'
  ) {
    ingest_tier = null;
  } else {
    ingest_tier = 'ALLOW';
  }
  return apiPost('/api/aacr_rag/search', {
    query,
    top_k,
    collection,
    ingest_tier,
  });
}

/**
 * Backward-compatible evidence search.
 * Options may be a patientId string (legacy) or `{ collection, top_k, patient_id }`.
 * Returns { status: 'live', items, collection, query, ruo: true }.
 */
export async function searchEvidence(query, options = {}) {
  const opts = typeof options === 'string' ? { patient_id: options } : (options || {});
  const body = await searchAacrEvidence({
    query,
    collection: opts.collection || 'aacr_2026_units',
    top_k: opts.top_k ?? opts.topK ?? 5,
    ingest_tier: opts.ingest_tier,
  });
  const results = Array.isArray(body?.results) ? body.results : Array.isArray(body) ? body : [];
  return {
    status: 'live',
    items: results,
    results,
    collection: body?.collection || opts.collection || 'aacr_2026_units',
    query: body?.query || query,
    ruo: body?.ruo !== false,
    raw: body,
  };
}

/** POST /api/tumor/ingest_ngs → { tumor_context, provenance } */
export async function ingestTumorNgsReport(reportPayload = {}) {
  const reportJson = reportPayload.report_json || reportPayload;
  const payload = {
    report_json: reportJson,
    report_text: reportPayload.report_text || null,
    platform: reportPayload.platform || reportJson?.platform || 'FoundationOne_CDx',
    report_source:
      reportPayload.report_source ||
      reportPayload.platform ||
      reportJson?.report_source ||
      reportJson?.platform ||
      'FoundationOne_CDx',
  };
  return apiPost('/api/tumor/ingest_ngs', payload);
}

function collectResistanceMutations(chart) {
  const out = [];
  const seen = new Set();
  const push = (m) => {
    if (!m) return;
    if (typeof m === 'string') {
      const gene = m.trim().split(/\s+/)[0];
      if (!gene) return;
      const key = m.trim().toLowerCase();
      if (seen.has(key)) return;
      seen.add(key);
      out.push({ gene, hgvs_p: m.trim().slice(gene.length).trim() || undefined });
      return;
    }
    const gene = firstDefined(m.gene, m.hugo_gene_symbol, m.symbol);
    if (!gene) return;
    const hgvs_p = firstDefined(m.hgvs_p, m.protein_change, m.variant, m.hgvs);
    const key = `${gene}|${hgvs_p || ''}`.toLowerCase();
    if (seen.has(key)) return;
    seen.add(key);
    out.push({
      gene,
      hgvs_p: hgvs_p || undefined,
      consequence: firstDefined(m.consequence, m.variant_type, m.classification) || undefined,
    });
  };
  const somatic = chart?.tumor_context?.somatic_mutations || chart?.mutations || [];
  const germline = (chart?.germline_variants || []).filter((v) => {
    const cls = String(firstDefined(v.classification, v.significance, v.clinvar_significance) || '').toLowerCase();
    // Include when classification missing or pathogenic / likely pathogenic.
    return !cls || /pathogenic|likely/.test(cls);
  });
  (Array.isArray(somatic) ? somatic : []).forEach(push);
  (Array.isArray(germline) ? germline : []).forEach(push);
  return out;
}

/** POST /api/resistance/predict */
export async function predictPatientResistance(patientChart) {
  const patient_id = firstDefined(patientChart?.patientId, patientChart?.patient_id, patientChart?.id);
  const disease = firstDefined(
    patientChart?.cancer_type,
    patientChart?.disease?.type,
    patientChart?.disease,
    patientChart?.diagnosis?.primary,
    'unknown',
  );
  const treatment_line = Number(
    firstDefined(
      patientChart?.stage_info?.treatment_line,
      patientChart?.treatment_line,
      1,
    ),
  ) || 1;
  const prior_therapies = [];
  const hist = patientChart?.treatment_history;
  if (Array.isArray(hist)) {
    hist.forEach((t) => {
      const label = firstDefined(t?.drug, t?.regimen, t?.name, typeof t === 'string' ? t : null);
      if (label) prior_therapies.push(String(label));
    });
  }
  return apiPost('/api/resistance/predict', {
    patient_id,
    disease: typeof disease === 'string' ? disease : String(disease),
    mutations: collectResistanceMutations(patientChart),
    current_drug_class: patientChart?.current_drug_class || null,
    current_regimen: patientChart?.current_regimen || null,
    treatment_line,
    prior_therapies,
  });
}

/** POST /api/care/monitoring_plan */
export async function fetchPatientMonitoringPlan(patientChart) {
  const ca125_series = firstDefined(
    patientChart?.therapy_fit_v4_input?.tier3_kinetics?.ca125_series,
    patientChart?.tumor_context?.ca125_history,
    patientChart?.ca125_history,
    patientChart?.biomarkers?.ca125_history,
    [],
  );
  const ca125_value = firstDefined(
    patientChart?.biomarkers?.ca125,
    patientChart?.ca125_value,
    patientChart?.labs?.ca125_value,
    null,
  );
  return apiPost('/api/care/monitoring_plan', {
    ca125_value: ca125_value == null ? null : Number(ca125_value),
    ca125_series: Array.isArray(ca125_series) ? ca125_series : [],
    treatment_ongoing: true,
    histotype: firstDefined(patientChart?.histotype, patientChart?.tumor_context?.histotype, 'HGSOC'),
  });
}

const DEFAULT_PGX_DRUGS = ['5-fluorouracil', 'capecitabine', 'irinotecan', 'carboplatin', 'olaparib'];

/** POST /api/care/pharmacogene_detect */
export async function screenPatientPharmacogenes(patientChart, candidateDrugs = []) {
  const germline_variants = (patientChart?.germline_variants || [])
    .map((v) => ({
      gene: firstDefined(v.gene, v.hugo_gene_symbol),
      variant: firstDefined(v.variant, v.hgvs_p, v.hgvs_c, v.protein_change, '') || '',
    }))
    .filter((v) => v.gene);
  const drugs = [];
  const seen = new Set();
  [...(candidateDrugs || []), ...DEFAULT_PGX_DRUGS].forEach((d) => {
    const name = String(d || '').trim();
    if (!name) return;
    const key = name.toLowerCase();
    if (seen.has(key)) return;
    seen.add(key);
    drugs.push(name);
  });
  return apiPost('/api/care/pharmacogene_detect', { germline_variants, drugs });
}

/** POST /api/dosing/guidance */
export async function fetchDosingGuidance({
  gene,
  variant,
  drug,
  treatment_line = 1,
  prior_therapies = [],
} = {}) {
  return apiPost('/api/dosing/guidance', {
    gene,
    variant,
    drug,
    treatment_line: treatment_line || 1,
    prior_therapies: prior_therapies || [],
  });
}

/**
 * Map TherapyFit V4 patient_8d_vector → doctor-portal mechanism_vector keys only.
 * testedAxes includes ONLY axes whose source d1..d8 value is non-null.
 */
export function deriveDoctor8dVectorFromV4(v4Response, patientChart) {
  const vec = v4Response?.patient_8d_vector || {};
  const clamp = (v) => {
    if (v === null || v === undefined || v === '') return null;
    const n = Number(v);
    if (!Number.isFinite(n)) return null;
    return Math.max(0, n);
  };
  const d1 = clamp(vec.d1_ddr_rs);
  const d2 = clamp(vec.d2_hibernation_sen);
  const d3 = clamp(vec.d3_rtk_egfr_addiction);
  const d4 = clamp(vec.d4_ras_raf_oncogenic);
  const d5 = clamp(vec.d5_io_effector);
  const d8 = clamp(vec.d8_angio_metabolic_safety);

  const mechanismVector = {};
  const testedAxes = [];
  if (d1 !== null) {
    mechanismVector.ddr = d1;
    mechanismVector.rss = d1;
    testedAxes.push('ddr', 'rss');
  }
  if (d2 !== null) {
    mechanismVector.efflux = d2;
    testedAxes.push('efflux');
  }
  if (d3 !== null) {
    mechanismVector.her2 = d3;
    testedAxes.push('her2');
  }
  if (d4 !== null) {
    mechanismVector.mapk = d4;
    mechanismVector.pi3k = d4;
    testedAxes.push('mapk', 'pi3k');
  }
  if (d5 !== null) {
    mechanismVector.io = d5;
    testedAxes.push('io');
  }
  if (d8 !== null) {
    mechanismVector.vegf = d8;
    testedAxes.push('vegf');
  }

  const germlineVariants = (patientChart?.germline_variants || [])
    .map((v) => ({
      gene: firstDefined(v.gene, v.hugo_gene_symbol),
      variant: firstDefined(v.variant, v.hgvs_p, v.hgvs_c, '') || '',
    }))
    .filter((v) => v.gene);

  return {
    mechanismVector,
    testedAxes: [...new Set(testedAxes)],
    germlineVariants,
    disease: firstDefined(
      patientChart?.cancer_type,
      patientChart?.disease?.type,
      patientChart?.disease,
      v4Response?.cancer_type,
      'hgsoc',
    ),
  };
}

/** POST /api/doctor/case-resolution */
export async function fetchDoctorCaseResolution({
  disease,
  mechanismVector,
  testedAxes,
  germlineVariants,
  locationState,
  counterfactualPatches,
  counterfactual_vector_patches,
  counterfactual_patches,
  ...options
} = {}) {
  const allowed = new Set(['ddr', 'mapk', 'pi3k', 'vegf', 'her2', 'io', 'efflux', 'rss']);
  const mechanism_vector = {};
  Object.entries(mechanismVector || {}).forEach(([k, v]) => {
    if (!allowed.has(k)) return;
    const n = Number(v);
    if (!Number.isFinite(n)) return;
    mechanism_vector[k] = n;
  });
  // PatientProfileContract: Optional[List[Dict[str, float]]] — never send {}.
  const rawPatches =
    counterfactual_vector_patches ??
    options.counterfactual_vector_patches ??
    counterfactualPatches ??
    counterfactual_patches ??
    options.counterfactual_patches ??
    null;

  let normalizedPatches = null;
  if (rawPatches == null) {
    normalizedPatches = null;
  } else if (Array.isArray(rawPatches)) {
    normalizedPatches = rawPatches;
  } else if (typeof rawPatches === 'object') {
    const entries = Object.entries(rawPatches);
    if (entries.length === 0) {
      normalizedPatches = null;
    } else if (
      entries.every(([, v]) => v && typeof v === 'object' && !Array.isArray(v))
    ) {
      // Named scenario map: { if_tmb_high_io: { io: 0.85 } } → [{ io: 0.85 }]
      normalizedPatches = entries.map(([, v]) => v);
    } else {
      // Flat vector patch: { io: 0.85 } → [{ io: 0.85 }]
      normalizedPatches = [rawPatches];
    }
  }

  return apiPost('/api/doctor/case-resolution', {
    disease: disease || 'hgsoc',
    mechanism_vector,
    tested_axes: Array.isArray(testedAxes) ? testedAxes.filter((a) => allowed.has(a)) : [],
    germline_variants: germlineVariants || [],
    location_state: locationState || null,
    counterfactual_vector_patches: normalizedPatches,
  });
}

/** POST /api/patients/:id/tumor-board-decision */
export async function submitTumorBoardDecision(patientId, decisionPayload = {}) {
  const attending_physician = decisionPayload.attending_physician;
  const selected_therapy = decisionPayload.selected_therapy;
  const selected_trial_nct = decisionPayload.selected_trial_nct ?? null;
  const door_state = decisionPayload.door_state ?? decisionPayload.active_door_snapshot ?? null;
  const rationale = decisionPayload.rationale || decisionPayload.clinical_rationale || '';
  const ordered_tests = Array.isArray(decisionPayload.ordered_tests)
    ? decisionPayload.ordered_tests
    : Array.isArray(decisionPayload.ordered_assays)
      ? decisionPayload.ordered_assays
      : [];
  const pgx_clearance = decisionPayload.pgx_clearance || '';
  const consensus_status = decisionPayload.consensus_status || 'APPROVED_RUO';
  return apiPost(`/api/patients/${encodeURIComponent(patientId)}/tumor-board-decision`, {
    attending_physician,
    selected_therapy,
    selected_trials: selected_trial_nct
      ? [selected_trial_nct]
      : (decisionPayload.selected_trials || []),
    selected_trial_nct: selected_trial_nct || null,
    active_door_snapshot: door_state || null,
    door_state: door_state || null,
    clinical_rationale: rationale || null,
    rationale: rationale || null,
    ordered_assays: ordered_tests || [],
    ordered_tests: ordered_tests || [],
    pgx_clearance: pgx_clearance || null,
    consensus_status,
  });
}

/** GET /api/patients/:id/tumor-board-decisions */
export async function fetchTumorBoardDecisions(patientId) {
  return apiGet(`/api/patients/${encodeURIComponent(patientId)}/tumor-board-decisions`);
}

/** True for AK / PT-0041 personal portal patients (NYC ovarian eligibility checklist). */
export function isAyeshaPatient(patientId) {
  const id = String(patientId || '').trim().toLowerCase();
  if (!id) return false;
  return id === 'pt-0041' || id === 'ak' || id === 'ayesha' || id.includes('ayesha');
}

/**
 * POST /api/patients/:id/regimen-hazard
 * Matrix-driven S/P/E + bilateral Noisy-OR regimen kill hazard.
 */
export async function evaluatePatientRegimenHazard(
  patientId,
  { drugNames = [], regimenMode = 'combination', useSequenceSignal = true } = {},
) {
  if (!patientId) throw new Error('patientId required for regimen-hazard');
  const drug_names = (Array.isArray(drugNames) ? drugNames : [])
    .map((d) => String(d || '').trim())
    .filter(Boolean);
  return apiPost(`/api/patients/${encodeURIComponent(patientId)}/regimen-hazard`, {
    drug_names,
    regimen_mode: regimenMode || 'combination',
    use_sequence_signal: Boolean(useSequenceSignal),
  });
}

/**
 * POST /api/aacr_rag/trials_moa — 609-trial 8D bilinear ranker.
 * patient_8d MUST use canonical v2 keys (d1_ddr_rs … d8_angio_metabolic_safety).
 * Response: { trials: { status, engine, ranked: [...] } } (or legacy array).
 */
export async function fetchBilinearTrialsMoa({
  patient8d,
  disease = null,
  activeDoor = null,
  contraindicatedBlacklist = [],
  parpFalsified = false,
  v14Subgates = null,
  topK = 8,
} = {}) {
  const patient_8d = patient8d && typeof patient8d === 'object' ? patient8d : null;
  if (!patient_8d) throw new Error('patient_8d (canonical d1..d8) required for trials_moa');
  const body = await apiPost('/api/aacr_rag/trials_moa', {
    patient_8d,
    disease: disease || null,
    active_door: activeDoor || null,
    contraindicated_blacklist: Array.isArray(contraindicatedBlacklist)
      ? contraindicatedBlacklist
      : [],
    parp_falsified: Boolean(parpFalsified),
    v14_subgates: v14Subgates || null,
    top_k: topK,
  });
  const ranked = Array.isArray(body?.trials?.ranked)
    ? body.trials.ranked
    : (Array.isArray(body?.trials) ? body.trials : []);
  return {
    ...body,
    ranked,
    engine: body?.trials?.engine || body?.engine || null,
    status: body?.trials?.status || body?.status || null,
  };
}

/**
 * POST /api/v1/trials/match_patient — PATH-A mechanism + SL-corroborated matches.
 * mutations: string[] like ["BRCA1 p.E23Vfs*17"]; biomarkers: Record<string,string>.
 */
export async function fetchPathATrialMatches({
  mutations = [],
  biomarkers = {},
  cancerType = null,
  topK = 6,
  enableSl = true,
} = {}) {
  const muts = (Array.isArray(mutations) ? mutations : [])
    .map((m) => String(m || '').trim())
    .filter(Boolean);
  const bios = {};
  if (biomarkers && typeof biomarkers === 'object') {
    Object.entries(biomarkers).forEach(([k, v]) => {
      if (v === null || v === undefined) return;
      if (typeof v === 'object') return;
      bios[k] = String(v);
    });
  }
  return apiPost('/api/v1/trials/match_patient', {
    mutations: muts,
    biomarkers: bios,
    cancer_type: cancerType || null,
    top_k: topK,
    enable_sl: Boolean(enableSl),
  });
}

/** GET /api/patient/ca125/history/:id */
export async function fetchPatientCa125History(patientId) {
  if (!patientId) throw new Error('patientId required for CA-125 history');
  return apiGet(`/api/patient/ca125/history/${encodeURIComponent(patientId)}`);
}

/** POST /api/patient/ca125/record/:id?value=&date= */
export async function recordPatientCa125Draw(patientId, { value, date } = {}) {
  if (!patientId) throw new Error('patientId required for CA-125 record');
  if (value === null || value === undefined || value === '') {
    throw new Error('CA-125 value required');
  }
  const qs = new URLSearchParams({
    value: String(value),
    date: String(date || new Date().toISOString().slice(0, 10)),
  });
  return apiPost(
    `/api/patient/ca125/record/${encodeURIComponent(patientId)}?${qs.toString()}`,
    {},
  );
}

/** POST /api/immunotherapy/arbiter/score — 3-compartment CAR-T / ICI arbiter (frozen v3). */
export async function scoreImmunotherapyArbiter(payload = {}) {
  return apiPost('/api/immunotherapy/arbiter/score', payload);
}

/** Split combination labels into atomic drug tokens (strip parenthetical gate/code annotations). */
export function splitRegimenDrugTokens(label) {
  // Live v4 labels: "Gemcitabine + Carboplatin (Bevacizumab Gate: …)", "Ceralasertib (AZD6738)"
  return String(label || '')
    .replace(/\s*\([^)]*\)/g, '')
    .split(/\s*[+/]\s*/)
    .map((s) => s.trim())
    .filter(Boolean);
}

/** Top 1–2 ranked_drugs → atomic drug name list for regimen-hazard sandbox. */
export function deriveDefaultRegimenDrugNames(v4Result, maxRanked = 2) {
  const ranked = Array.isArray(v4Result?.ranked_drugs) ? v4Result.ranked_drugs : [];
  const names = [];
  for (const d of ranked.slice(0, maxRanked)) {
    const label = firstDefined(d?.drug_name, d?.drug, d?.name, '');
    for (const tok of splitRegimenDrugTokens(label)) {
      if (!names.some((n) => n.toLowerCase() === tok.toLowerCase())) names.push(tok);
    }
  }
  return names;
}

/** Build PATH-A mutation string tokens from chart somatic + germline. */
export function buildPathAMutationTokens(chart) {
  const objs = collectMutationObjects(chart);
  const out = [];
  const seen = new Set();
  for (const m of objs) {
    const tok = m._token || mutationToken(m);
    if (!tok || seen.has(tok)) continue;
    seen.add(tok);
    out.push(tok);
  }
  return out;
}

/** Coerce chart biomarkers to Record<string,string> (no nulls/objects). */
export function buildPathABiomarkers(chart) {
  const req = buildMatchPatientRequest(chart || {}, { topK: 6 });
  return req.biomarkers || {};
}

/** Extract parp_falsified boolean from Therapy Fit v4 response (no invention). */
export function extractParpFalsified(v4Result) {
  const gate = v4Result?.parp_falsification_gate;
  if (gate === true) return true;
  if (gate && typeof gate === 'object') {
    if (gate.falsified === true || gate.tripped === true) return true;
  }
  const s = String(gate || '').toUpperCase();
  return s.includes('FALSIF');
}

/** Normalize blacklist array of drug names from v4. */
export function extractContraindicatedBlacklist(v4Result) {
  const raw =
    v4Result?.contraindicated_blacklist
    || v4Result?.blacklisted_drugs
    || [];
  const list = Array.isArray(raw) ? raw : Object.values(raw || {});
  return list
    .map((x) => (typeof x === 'string' ? x : (x?.drug_name || x?.drug || x?.name || '')))
    .map((s) => String(s || '').trim())
    .filter(Boolean);
}
