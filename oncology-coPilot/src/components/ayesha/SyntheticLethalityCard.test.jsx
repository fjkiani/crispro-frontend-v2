/**
 * FE-CRIT-001 regression guard (v0.4.0-alpha PLAN §3 FE-PR-A).
 *
 * The pre-fix filter used
 *   allow.has(String(d?.target_pathway || ''))
 * with allow = new Set(['ATR','WEE1']) (checkpoint) and Set(['HR','PARP']) (parp).
 * Real AK MBD4-LOF bundle rows carry `axis` (e.g. 'atr_wee1', 'parp_inhibitors')
 * and either omit `target_pathway` or ship long-form prose — so the pre-fix
 * filter matched zero rows in production.
 *
 * Post-fix filter is d.axis === 'atr_wee1' / 'parp_inhibitors'.
 *
 * These tests use an AK-shaped fixture and assert both opportunity blocks
 * render their expected drug names in the DOM.
 */

import React from 'react';
import { render, screen } from '@testing-library/react';
import { describe, test, expect } from 'vitest';
import { SyntheticLethalityCard } from './SyntheticLethalityCard';
import mbd4Bundle from './__tests__/fixtures/mbd4_sl_bundle_simulated.json';

describe('SyntheticLethalityCard — FE-CRIT-001 axis filter regression', () => {
  test('checkpoint block renders ATR/WEE1 drug rows from AK bundle', () => {
    render(<SyntheticLethalityCard slData={mbd4Bundle} levelKey="L1" />);

    // Post-fix, checkpointDrugs contains adavosertib (WEE1), berzosertib (ATR),
    // and ceralasertib (ATR). The card slices to top 3 in the checkpoint block
    // so all three should surface as visible drug_name Typography nodes.
    expect(screen.getByText('adavosertib')).toBeInTheDocument();
    expect(screen.getByText('berzosertib')).toBeInTheDocument();
    expect(screen.getByText('ceralasertib')).toBeInTheDocument();
  });

  test('PARP block renders olaparib + talazoparib from AK bundle', () => {
    render(<SyntheticLethalityCard slData={mbd4Bundle} levelKey="L1" />);

    // parpDrugs is sliced to top 2 — both should surface.
    expect(screen.getByText('olaparib')).toBeInTheDocument();
    expect(screen.getByText('talazoparib')).toBeInTheDocument();
  });

  test('pre-fix behavior falsified: rows using ONLY target_pathway are dropped', () => {
    // Simulate a bundle where drugs carry target_pathway matching the pre-fix
    // allowlist but have NO `axis` field. Pre-fix these matched; post-fix they
    // must NOT — because the filter now requires `axis`, not `target_pathway`.
    const preFixShape = {
      ...mbd4Bundle,
      recommended_drugs: [
        {
          drug_name: 'ghost-adavosertib',
          target: 'WEE1',
          target_pathway: 'WEE1',
        },
        {
          drug_name: 'ghost-olaparib',
          target: 'PARP1',
          target_pathway: 'PARP',
        },
      ],
    };
    render(<SyntheticLethalityCard slData={preFixShape} levelKey="L1" />);
    expect(screen.queryByText('ghost-adavosertib')).toBeNull();
    expect(screen.queryByText('ghost-olaparib')).toBeNull();
  });

  test('cytidine_analogs rows are NOT surfaced in checkpoint or PARP blocks', () => {
    render(<SyntheticLethalityCard slData={mbd4Bundle} levelKey="L1" />);
    // cytarabine/decitabine belong to axis='cytidine_analogs' — neither the
    // checkpoint nor the PARP block should render them, since the two blocks
    // filter to atr_wee1 and parp_inhibitors respectively.
    expect(screen.queryByText('cytarabine')).toBeNull();
    expect(screen.queryByText('decitabine')).toBeNull();
  });
});
