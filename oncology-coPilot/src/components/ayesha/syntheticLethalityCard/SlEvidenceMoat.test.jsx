/**
 * FE-PR-B, v0.4.0-alpha PLAN §3 — SlEvidenceMoat unit tests.
 *
 * Fixture source: real AK MBD4-LOF bundle
 * (`src/oncology_arbiter/api/static/demo_samples/ak_mbd4_lof_case.json`)
 * shape at `synthetic_lethality.provenance.evidence_matrix.rows[axis=atr_wee1]
 *          .auxiliary_evidence`.
 *
 * The 6 aux entries carry the 6 anchor stats. This suite verifies:
 *  1. All 6 rows render.
 *  2. TP53_mutant_only row is pinned to top with the Alpha-stat chip.
 *  3. TP53 p-value renders in 3 sig figs (0.00300 or similar) at bold weight.
 */
import React from 'react';
import { render, screen } from '@testing-library/react';
import { describe, test, expect } from 'vitest';
import { SlEvidenceMoat } from './SlEvidenceMoat';

const AK_AUX = [
  { modality: 'stress_test', stratifier: 'MSI_purge',            p_value: 0.015328932966132268, effect_size: -0.6227047947387747, n_mut: 10, n_wt: 906 },
  { modality: 'stress_test', stratifier: 'TP53_mutant_only',     p_value: 0.003002668797799231, effect_size: -0.7404782024497254, n_mut: 11, n_wt: 619 },
  { modality: 'stress_test', stratifier: 'leave_one_out_LOF',    p_value: 0.045165724128583974, effect_size: null,                n_mut: 13, n_wt: 914 },
  { modality: 'stress_test', stratifier: 'non_bowel_lineage',    p_value: 0.025330355089523290, effect_size: -0.5988100454283156, n_mut: 9,  n_wt: 873 },
  { modality: 'axis_partner', stratifier: 'MBD4_LOF_vs_WT',      p_value: 0.074457053439752630, effect_size: -0.3594348912682576, n_mut: 15, n_wt: 920 },
  { modality: 'falsification_arm', stratifier: 'PARP1_expression_LOF_vs_comparator', p_value: 0.6047878879741422, effect_size: null, n_mut: 19, n_wt: 1498 },
];

describe('SlEvidenceMoat', () => {
  test('renders all 6 auxiliary_evidence rows from the AK bundle', () => {
    render(<SlEvidenceMoat auxiliary={AK_AUX} />);
    expect(screen.getByTestId('sl-moat-row-MSI_purge')).toBeInTheDocument();
    expect(screen.getByTestId('sl-moat-row-TP53_mutant_only')).toBeInTheDocument();
    expect(screen.getByTestId('sl-moat-row-leave_one_out_LOF')).toBeInTheDocument();
    expect(screen.getByTestId('sl-moat-row-non_bowel_lineage')).toBeInTheDocument();
    expect(screen.getByTestId('sl-moat-row-MBD4_LOF_vs_WT')).toBeInTheDocument();
    expect(screen.getByTestId('sl-moat-row-PARP1_expression_LOF_vs_comparator')).toBeInTheDocument();
  });

  test('TP53_mutant_only row is pinned to top with Alpha-stat chip', () => {
    const { container } = render(<SlEvidenceMoat auxiliary={AK_AUX} />);
    // Alpha-stat chip should render exactly once (only under the TP53 row)
    expect(screen.getByTestId('sl-moat-alpha-chip')).toBeInTheDocument();
    // The TP53 row should be first — collect all row testids in DOM order.
    const rows = container.querySelectorAll('[data-testid^="sl-moat-row-"]');
    expect(rows.length).toBe(6);
    expect(rows[0].getAttribute('data-testid')).toBe('sl-moat-row-TP53_mutant_only');
  });

  test('TP53 p-value renders in 3 significant figures with real AK value', () => {
    render(<SlEvidenceMoat auxiliary={AK_AUX} />);
    // Real AK bundle p=0.003002668797799231 → 3 sig figs is 0.00300.
    // Number(0.003002668).toPrecision(3) === '0.00300'
    expect(screen.getByText(/p\s*=\s*0\.00300/)).toBeInTheDocument();
  });
});
