/**
 * FE-PR-B, v0.4.0-alpha PLAN §3 — AlphaStatCallout unit tests.
 *
 * Trigger contract:
 *   evidence_matrix.rows must contain a row with
 *     manuscript_claim_type === 'primary_new_candidate_axis'
 *   AND that row's auxiliary_evidence must contain an entry with
 *     stratifier === 'TP53_mutant_only' AND p_value < 0.005.
 *
 * The AK MBD4-LOF bundle satisfies this: p=0.003002668, d=-0.7404782.
 */
import React from 'react';
import { render, screen } from '@testing-library/react';
import { describe, test, expect } from 'vitest';
import { AlphaStatCallout } from './AlphaStatCallout';

const AK_EVIDENCE_MATRIX = {
  rows: [
    {
      axis: 'atr_wee1',
      axis_label: 'ATR / WEE1',
      manuscript_claim_type: 'primary_new_candidate_axis',
      auxiliary_evidence: [
        { modality: 'stress_test', stratifier: 'MSI_purge',        p_value: 0.015328932966132268 },
        { modality: 'stress_test', stratifier: 'TP53_mutant_only', p_value: 0.003002668797799231, effect_size: -0.7404782024497254 },
      ],
    },
    { axis: 'parp_inhibitors', manuscript_claim_type: 'falsified_mechanism' },
  ],
};

describe('AlphaStatCallout', () => {
  test('renders callout when AK bundle evidence_matrix satisfies trigger', () => {
    render(<AlphaStatCallout evidenceMatrix={AK_EVIDENCE_MATRIX} />);
    expect(screen.getByTestId('alpha-stat-callout')).toBeInTheDocument();
    // p and d chips reflect the real AK values, 3 sig fig / 2 dec
    expect(screen.getByText(/p\s*=\s*0\.00300/)).toBeInTheDocument();
    expect(screen.getByText(/d\s*=\s*-0\.74/)).toBeInTheDocument();
  });

  test('renders nothing when no primary_new_candidate_axis row is present', () => {
    const em = {
      rows: [
        {
          axis: 'other',
          manuscript_claim_type: 'validated_benchmark',
          auxiliary_evidence: [
            { stratifier: 'TP53_mutant_only', p_value: 0.001 }, // qualifying p, but wrong claim
          ],
        },
      ],
    };
    const { container } = render(<AlphaStatCallout evidenceMatrix={em} />);
    expect(container.firstChild).toBeNull();
  });

  test('renders nothing when TP53_mutant_only p_value is >= 0.005', () => {
    const em = {
      rows: [
        {
          axis: 'atr_wee1',
          manuscript_claim_type: 'primary_new_candidate_axis',
          auxiliary_evidence: [
            { stratifier: 'TP53_mutant_only', p_value: 0.006 }, // above threshold
          ],
        },
      ],
    };
    const { container } = render(<AlphaStatCallout evidenceMatrix={em} />);
    expect(container.firstChild).toBeNull();
  });
});
