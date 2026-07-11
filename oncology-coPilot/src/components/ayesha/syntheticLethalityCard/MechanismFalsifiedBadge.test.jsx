/**
 * FE-PR-B, v0.4.0-alpha PLAN §3 — MechanismFalsifiedBadge unit tests.
 *
 * The badge:
 *   - renders iff claimType === 'falsified_mechanism' (not for other claims)
 *   - is a click-to-open focusable panel (not a tooltip — a11y)
 *   - renders the 575-char narrative VERBATIM
 */
import React from 'react';
import { render, screen, fireEvent } from '@testing-library/react';
import { describe, test, expect, vi } from 'vitest';
import { MechanismFalsifiedBadge } from './MechanismFalsifiedBadge';

const AK_NARRATIVE =
  'Falsified mechanism — PARP inhibitors (e.g., olaparib, talazoparib) are NOT recommended for MBD4-LOF tumors on a transcriptional-upregulation basis. In the MBD4-LOF-vs-comparator stress test, PARP1 pharmacological response (LN_IC50 vs. GDSC PARP inhibitor arm) shows a null effect (p=0.6047878879741422, n=19/1498), which does not support PARP1 as a synthetic-lethal partner in this indication. See ATR/WEE1 axis for the recommended candidate dependency — the checkpoint axis retains a strong signal in the TP53-mutant subset (p=0.003 stress test, d=-0.74).';

describe('MechanismFalsifiedBadge', () => {
  test('renders nothing when claim type is not falsified_mechanism', () => {
    const { container } = render(
      <MechanismFalsifiedBadge claimType="primary_new_candidate_axis" narrative="anything" />,
    );
    expect(container.firstChild).toBeNull();
  });

  test('renders the AK 575-char narrative verbatim after the badge is opened', () => {
    render(<MechanismFalsifiedBadge claimType="falsified_mechanism" narrative={AK_NARRATIVE} />);
    // Badge itself is present up-front
    expect(screen.getByTestId('mechanism-falsified-badge')).toBeInTheDocument();
    // Panel is collapsed initially — click the header to expand
    const header = screen.getByRole('button', { name: /toggle falsification narrative panel/i });
    fireEvent.click(header);
    // Narrative renders verbatim (all 575 chars)
    const narrativeEl = screen.getByTestId('mechanism-falsified-narrative');
    expect(narrativeEl.textContent).toBe(AK_NARRATIVE);
    expect(narrativeEl.textContent.length).toBe(AK_NARRATIVE.length);
  });

  test('cross-link fires onCrossLink("atr_wee1") when clicked', () => {
    const spy = vi.fn();
    render(
      <MechanismFalsifiedBadge
        claimType="falsified_mechanism"
        narrative={AK_NARRATIVE}
        onCrossLink={spy}
      />,
    );
    // Open the panel first (cross-link is inside the collapse)
    fireEvent.click(screen.getByRole('button', { name: /toggle falsification narrative panel/i }));
    fireEvent.click(screen.getByText(/see atr\/wee1 row/i));
    expect(spy).toHaveBeenCalledTimes(1);
    expect(spy).toHaveBeenCalledWith('atr_wee1');
  });
});
