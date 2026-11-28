/**
 * useSyntheticLethality Hook
 * 
 * React hook for fetching synthetic lethality analysis from backend API.
 * 
 * Purpose: Fetch SL analysis for patient mutations (e.g., MBD4+TP53 → PARP/ATR opportunities)
 * API Endpoint: POST /api/agents/synthetic_lethality
 * 
 * Returns: { slResult, loading, error, analyzeSL, resetSL }
 */
import { useState, useCallback } from 'react';
import { AYESHA_11_17_25_PROFILE } from '../constants/patients/ayesha_11_17_25';
import { API_ROOT } from '../lib/apiConfig';


export function _inferConsequenceFromHgvs(hgvsP, hgvsC, fallback = 'missense_variant') {
  const p = (hgvsP || '').toLowerCase();
  const c = (hgvsC || '').toLowerCase();

  // Common HGVS patterns:
  // - "fs" indicates frameshift (e.g., p.K431Nfs*54)
  // - "*" indicates stop gained / truncation (e.g., p.R213*)
  if (p.includes('fs')) return 'frameshift_variant';
  if (p.includes('*')) return 'stop_gained';
  if (c.includes('del') || c.includes('dup') || c.includes('ins')) return 'frameshift_variant';
  return fallback;
}

export function _pickHgvsP(m) {
  // Prefer protein HGVS for SL logic (flags/hotspot parsing)
  return (
    m?.protein_change ||
    m?.hgvs_p ||
    (typeof m?.variant === 'string' && m.variant.startsWith('p.') ? m.variant : null) ||
    null
  );
}

export function _pickHgvsC(m) {
  // Keep c. HGVS for provenance; do not confuse it with protein HGVS
  return (typeof m?.variant === 'string' && m.variant.startsWith('c.')) ? m.variant : (m?.hgvs_c || null);
}

export const SL_ENDPOINT_PATH = '/api/agents/synthetic_lethality';

/**
 * Build the full SL mutation list (germline + somatic) from a patient profile.
 * No gene is dropped: every mutation present in the profile is sent.
 */
export function buildSlMutationsFromProfile(patientData = {}) {
  const mutations = [];

  (patientData?.germline?.mutations || []).forEach((m) => {
    if (!m?.gene) return;
    mutations.push({
      gene: m.gene,
      hgvs_p: _pickHgvsP(m),
      hgvs_c: _pickHgvsC(m),
      consequence:
        m.variant_type ||
        m.consequence ||
        _inferConsequenceFromHgvs(_pickHgvsP(m), _pickHgvsC(m), 'missense_variant'),
      chrom: m.chromosome || m.chrom || null,
      pos: m.position || m.pos || null,
      ref: m.ref || null,
      alt: m.alt || null,
      build: m.build || 'GRCh38',
    });
  });

  (patientData?.tumor_context?.somatic_mutations || []).forEach((m) => {
    if (!m?.gene) return;
    const hgvsP = m.protein_change || m.hgvs_p || m.variant || null;
    const hgvsC =
      m.hgvs_c ||
      (typeof m.variant === 'string' && m.variant.startsWith('c.') ? m.variant : null);
    mutations.push({
      gene: m.gene,
      hgvs_p: hgvsP,
      hgvs_c: hgvsC,
      consequence:
        m.variant_type || m.consequence || _inferConsequenceFromHgvs(hgvsP, hgvsC, 'missense_variant'),
      chrom: m.chromosome || m.chrom || null,
      pos: m.position || m.pos || null,
      ref: m.ref || null,
      alt: m.alt || null,
      build: m.build || 'GRCh38',
    });
  });

  return mutations;
}

/**
 * Backend-only drug list. Returns [] when the backend returns nothing;
 * never synthesizes drug names client-side.
 */
export function getBackendRecommendedDrugs(data) {
  return Array.isArray(data?.recommended_drugs) ? data.recommended_drugs : [];
}

/**
 * Map backend `recommended_drugs` rows to the display shape used by
 * therapy list components. Only fields supplied by the backend are copied.
 */
export function normalizeRecommendedDrugs(data) {
  return getBackendRecommendedDrugs(data)
    .map((d) => {
      const drug = d?.drug_name || d?.drug || d?.name || null;
      if (!drug) return null;
      const conf = d.confidence ?? d.score ?? null;
      return {
        ...d,
        drug,
        target: d.target ?? d.matrix_axis ?? null,
        confidence: typeof conf === 'number' ? conf : null,
        mechanism: d.mechanism ?? d.rationale ?? null,
        evidence_tier: d.evidence_tier ?? d.tier ?? null,
        fda_approved: typeof d.fda_approved === 'boolean' ? d.fda_approved : null,
        sensitivity: d.sensitivity ?? null,
      };
    })
    .filter(Boolean);
}

/**
 * POST to the canonical SL endpoint. Throws on non-2xx.
 */
export async function postSyntheticLethality(body, { signal } = {}) {
  const response = await fetch(`${API_ROOT}${SL_ENDPOINT_PATH}`, {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify(body),
    signal,
  });
  if (!response.ok) {
    const errorData = await response
      .json()
      .catch(() => ({ detail: `HTTP ${response.status}: ${response.statusText}` }));
    throw new Error(errorData.detail || `HTTP error! status: ${response.status}`);
  }
  return response.json();
}

export const useSyntheticLethality = () => {
  const [slResult, setSlResult] = useState(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState(null);

  const analyzeSL = useCallback(async (patientData = AYESHA_11_17_25_PROFILE) => {
    setLoading(true);
    setError(null);

    try {
      const mutations = buildSlMutationsFromProfile(patientData);

      // If no mutations found, return early
      if (mutations.length === 0) {
        setError('No mutations found in patient profile');
        setLoading(false);
        return;
      }

      // Build request body
      const diseaseType = patientData.disease?.type || 'ovarian_cancer';
      const disease = diseaseType.replace(/_/g, ' ').replace('hgs', '').trim() || 'ovarian_cancer';

      const requestBody = {
        disease: disease,
        mutations: mutations,
        options: {
          model_id: "evo2_7b",
          include_explanations: true,
          explanation_audience: "clinician",
          resolve_hgvs_to_grch38: true,
          true_scoring_required: true
        }
      };

      console.log('[useSyntheticLethality] Request:', {
        disease,
        mutationCount: mutations.length,
        mutations: mutations.map(m => `${m.gene} ${m.hgvs_p || ''}`)
      });

      // Add timeout controller (60 seconds)
      const controller = new AbortController();
      const timeoutId = setTimeout(() => controller.abort(), 60000);

      let data;
      try {
        data = await postSyntheticLethality(requestBody, { signal: controller.signal });
      } finally {
        clearTimeout(timeoutId);
      }
      console.log('[useSyntheticLethality] Response:', {
        slDetected: data.synthetic_lethality_detected,
        suggestedTherapy: data.suggested_therapy,
        drugCount: getBackendRecommendedDrugs(data).length,
        brokenPathways: data.broken_pathways?.length || 0,
        essentialPathways: data.essential_pathways?.length || 0
      });

      setSlResult({ ...data, recommended_drugs: getBackendRecommendedDrugs(data) });
    } catch (err) {
      if (err.name === 'AbortError') {
        setError('SL analysis timed out after 60 seconds. The backend may be slow or unresponsive.');
      } else {
        setError(err.message || 'Failed to analyze synthetic lethality');
      }
      console.error('[useSyntheticLethality] Error:', err);
      setSlResult(null);
    } finally {
      setLoading(false);
    }
  }, []);

  const resetSL = useCallback(() => {
    setSlResult(null);
    setLoading(false);
    setError(null);
  }, []);

  return { slResult, loading, error, analyzeSL, resetSL };
};
