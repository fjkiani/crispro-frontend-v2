import { SIGNAL_DEFINITIONS } from '../constants/kill-chain/signalDefinitions';
import { CLINICAL_TEST_REGISTRY } from '../constants/clinicalTestRegistry';

/** Registry slug aliases → SIGNAL_DEFINITIONS.slug */
const SLUG_ALIASES = {
  hrd_score: 'hrd',
  ca125_kinetics: 'ca-125',
  ctdna_mrd: 'ctdna',
  rna_expression: 'rna-seq',
  somatic_ngs: 'somatic-ngs',
};

export function normalizeTestSlug(slug) {
  if (!slug) return null;
  return SLUG_ALIASES[slug] || slug;
}

export function signalIdsForTestSlug(testSlug) {
  const norm = normalizeTestSlug(testSlug);
  if (!norm) return null;

  const entry = CLINICAL_TEST_REGISTRY[norm] || CLINICAL_TEST_REGISTRY[testSlug];
  const signalSlugs = new Set();
  if (entry) {
    const primary = norm.replace(/_/g, '-');
    signalSlugs.add(primary);
    if (norm === 'hrd') signalSlugs.add('hrd');
    if (norm === 'ca125_kinetics') signalSlugs.add('ca-125');
  }

  const ids = Object.values(SIGNAL_DEFINITIONS)
    .filter((def) => signalSlugs.has(def.slug))
    .map((def) => def.id);

  return ids.length ? ids : null;
}

export function filterSignalsForTest(signals, testSlug) {
  if (!testSlug) return signals;
  const allowed = signalIdsForTestSlug(testSlug);
  if (!allowed) return signals;
  const out = {};
  allowed.forEach((id) => {
    if (signals[id]) out[id] = signals[id];
  });
  return out;
}