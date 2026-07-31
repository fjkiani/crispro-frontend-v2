/**
 * RES-E2E-F2: PIK3CA E542K demo dataset for the target-validation demo flow.
 * Consumed by config/demoConfigs.js as `PIK3CA_DEMO_DATA` and rendered by the
 * demo-stages cards. RUO scaffold data — describes the demo surface, not a
 * clinical result.
 */
export const PIK3CA_DEMO_DATA = {
  target: {
    gene: 'PIK3CA',
    variant: 'E542K',
    hgvs_p: 'p.Glu542Lys',
    disease: 'Breast / Colorectal Cancer',
    mechanism: 'PI3Kα helical-domain activating mutation → AKT/mTOR signaling',
  },
  acquisition: {
    uniprot_id: 'P42336',
    pdb_ids: ['4JPS', '5DXT'],
    expression_context: 'Solid tumor (luminal breast)',
  },
  intelligence: {
    druggability_score: 0.83,
    known_inhibitors: ['Alpelisib', 'Inavolisib'],
    resistance_axes: ['PI3K pathway reactivation', 'RTK bypass'],
  },
  vulnerability: {
    vulnerable_subdomain: 'Helical domain (residues 542–546)',
    dependency_score: 0.78,
  },
  validation: {
    structural_confidence: 0.9,
    ortholog_conservation: 'High',
  },
  lethality: {
    synthetic_lethal_partners: ['AKT1', 'mTOR', 'PIM1'],
    selectivity_window: 'Tumor > normal (mutant-selective)',
  },
  battle_plan: {
    recommended_modality: 'Mutant-selective small-molecule inhibitor',
    next_steps: ['Biophysical confirmation', 'Cell-line dependency screen'],
  },
};

export default PIK3CA_DEMO_DATA;
