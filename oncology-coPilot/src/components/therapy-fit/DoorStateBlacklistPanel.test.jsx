import React from 'react';
import { describe, it, expect } from 'vitest';
import { render, screen } from '@testing-library/react';
import DoorStateBlacklistPanel from './DoorStateBlacklistPanel';

const baseBundle = {
  active_door: 'Door 1',
  blacklisted_drugs: [
    { drug: 'Olaparib', reason: 'PARP genotype falsification' },
    { drug: 'Vismodegib', reason: 'Door-2 block' },
  ],
  ranked_drugs: [
    { drug: 'Carboplatin', score: 0.81 },
    { drug: 'Bevacizumab', score: 0.7 },
  ],
  parp_falsification_gate: 'GENOTYPE_FALSIFIED',
};

describe('DoorStateBlacklistPanel', () => {
  it('renders active_door, blacklisted_drugs, ranked_drugs and parp_falsification_gate', () => {
    render(<DoorStateBlacklistPanel bundle={{ ...baseBundle, pillar_e_v14: null }} />);

    expect(screen.getByText(/active_door: Door 1/)).toBeInTheDocument();
    expect(screen.getByText('Olaparib: PARP genotype falsification')).toBeInTheDocument();
    expect(screen.getByText('Vismodegib: Door-2 block')).toBeInTheDocument();
    expect(screen.getByText('Carboplatin')).toBeInTheDocument();
    expect(screen.getByText('Bevacizumab')).toBeInTheDocument();
    expect(screen.getByText(/PARP falsification gate tripped/)).toBeInTheDocument();
    expect(screen.getByText('GENOTYPE_FALSIFIED')).toBeInTheDocument();
  });

  it('renders a non-tripped parp_falsification_gate object as details', () => {
    render(
      <DoorStateBlacklistPanel
        bundle={{ ...baseBundle, parp_falsification_gate: { falsified: false } }}
      />,
    );
    expect(screen.getByText('parp_falsification_gate')).toBeInTheDocument();
    expect(screen.queryByText(/PARP falsification gate tripped/)).not.toBeInTheDocument();
  });

  it('renders UNMEASURED (RNA Required) when pillar_e_v14 is null', () => {
    render(<DoorStateBlacklistPanel bundle={{ ...baseBundle, pillar_e_v14: null }} />);
    expect(screen.getByText('pillar_e_v14')).toBeInTheDocument();
    expect(screen.getAllByText('UNMEASURED (RNA Required)').length).toBeGreaterThan(0);
  });

  it('renders the measured pillar value instead of UNMEASURED when pillar_e_v14 is present and pillar_e_v12 is too', () => {
    render(
      <DoorStateBlacklistPanel
        bundle={{
          ...baseBundle,
          pillar_e_v14: { score: 0.62 },
          pillar_e_v12: { score: 0.4 },
        }}
      />,
    );
    expect(screen.getByText(/score: 0.620/)).toBeInTheDocument();
    expect(screen.queryByText('UNMEASURED (RNA Required)')).not.toBeInTheDocument();
  });

  it('renders nothing for a null bundle', () => {
    const { container } = render(<DoorStateBlacklistPanel bundle={null} />);
    expect(container).toBeEmptyDOMElement();
  });
});
