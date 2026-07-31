/**
 * RES-E2E-F2: Evidence-intelligence payloads for the Target Dossier
 * EvidenceIntelligencePanel. Keyed by backend `endpoint_name` (the panel does
 * `evidenceIntelligence[endpoint]`). Each entry carries the shape the
 * sub-components read:
 *   dataProvenance.summary, evidenceBreakdown[], comparativeIntelligence{benchmarks[]},
 *   biotechContext{summary}, decision
 *
 * These are RUO demo/scaffold payloads — they describe the analysis surface,
 * not clinical claims.
 */

const buildEntry = ({ title, summary, evidence, benchmarks, context, decision }) => ({
  dataProvenance: { summary },
  evidenceBreakdown: evidence,
  comparativeIntelligence: { title, benchmarks },
  biotechContext: { summary: context },
  decision,
});

const evidenceIntelligence = {
  ind_package: buildEntry({
    title: 'IND Package Readiness',
    summary: 'Investigational New Drug enabling evidence — RUO scaffold.',
    evidence: [
      '🎯 Target Validation: mechanism-of-action evidence assembled',
      '🔬 Preclinical: in vitro / in vivo efficacy package pending',
      '📊 Biomarker: companion-diagnostic strategy defined',
      '⚖️ Regulatory: RUO — not for clinical decision-making',
    ],
    benchmarks: [
      { tool: 'CrisPRO Dossier', score: 0.86, status: 'OUR_DESIGN' },
      { tool: 'Baseline Review', score: 0.62, status: 'REFERENCE' },
    ],
    context: 'IND-enabling evidence package assembled for research review.',
    decision: 'Proceed to regulated preclinical studies (RUO gate).',
  }),

  generate_optimized_guide_rna: buildEntry({
    title: 'Guide RNA Optimization',
    summary: 'CRISPR guide-RNA design — on/off-target evidence.',
    evidence: [
      '🧬 On-target: predicted cutting efficiency scored',
      '🎯 Off-target: genome-wide specificity profiled',
      '📊 Deliverability: PAM + chromatin accessibility weighed',
    ],
    benchmarks: [
      { guide: 'CrisPRO Optimized', efficacy: 0.91, status: 'OUR_DESIGN' },
      { guide: 'Consensus Reference', efficacy: 0.74, status: 'REFERENCE' },
    ],
    context: 'Guide ranked by composite on/off-target score.',
    decision: 'Advance top guide to empirical validation.',
  }),

  generate_protein_inhibitor: buildEntry({
    title: 'Protein Inhibitor Forge',
    summary: 'De novo inhibitor design against the vulnerable subdomain.',
    evidence: [
      '💊 Affinity: predicted binding free energy ranked',
      '🎯 Selectivity: off-target proteome screened',
      '🧬 Developability: stability / aggregation scored',
    ],
    benchmarks: [
      { protein: 'CrisPRO Forged', affinity: 0.88, status: 'OUR_DESIGN' },
      { protein: 'Known Inhibitor', affinity: 0.70, status: 'REFERENCE' },
    ],
    context: 'Inhibitor forged against the vulnerable subdomain.',
    decision: 'Advance lead to biophysical confirmation.',
  }),
};

// Safe fallback so the panel renders for any endpoint_name not enumerated above.
const fallback = buildEntry({
  title: 'Evidence Intelligence',
  summary: 'Evidence intelligence — RUO scaffold.',
  evidence: ['📊 Analysis: evidence assembled for review'],
  benchmarks: [{ tool: 'CrisPRO', score: 0.8, status: 'OUR_DESIGN' }],
  context: 'Evidence intelligence surface.',
  decision: 'Review evidence (RUO).',
});

export default new Proxy(evidenceIntelligence, {
  get(target, prop) {
    return prop in target ? target[prop] : (typeof prop === 'string' ? fallback : undefined);
  },
});
