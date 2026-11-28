import { describe, it, expect, vi, beforeEach, afterEach } from 'vitest';
import { renderHook, act } from '@testing-library/react';
import { useSyntheticLethality, normalizeRecommendedDrugs } from './useSyntheticLethality';
import { useSyntheticLethality as useComponentSL } from '../components/SyntheticLethality/hooks/useSyntheticLethality';

const PROFILE = {
  disease: { type: 'ovarian_cancer_hgs' },
  germline: {
    mutations: [
      { gene: 'MBD4', variant: 'c.1293delA', protein_change: 'p.K431Nfs*54' },
      { gene: 'BRCA2', variant: 'c.1A>G', protein_change: 'p.M1V' },
    ],
  },
  tumor_context: { somatic_mutations: [{ gene: 'TP53', hgvs_p: 'p.R175H' }] },
};

const jsonResponse = (body) => ({ ok: true, status: 200, json: async () => body });
const FORBIDDEN = /olaparib|niraparib|rucaparib|ceralasertib|berzosertib|adavosertib|carboplatin/i;

describe('useSyntheticLethality (root hook)', () => {
  beforeEach(() => {
    vi.spyOn(console, 'log').mockImplementation(() => {});
    vi.spyOn(console, 'error').mockImplementation(() => {});
  });
  afterEach(() => {
    vi.restoreAllMocks();
    vi.unstubAllGlobals();
  });

  it('calls only /api/agents/synthetic_lethality with the full mutation list', async () => {
    const fetchMock = vi.fn().mockResolvedValue(
      jsonResponse({ synthetic_lethality_detected: true, recommended_drugs: [] }),
    );
    vi.stubGlobal('fetch', fetchMock);

    const { result } = renderHook(() => useSyntheticLethality());
    await act(async () => {
      await result.current.analyzeSL(PROFILE);
    });

    expect(fetchMock).toHaveBeenCalledTimes(1);
    const [url, init] = fetchMock.mock.calls[0];
    expect(url).toMatch(/\/api\/agents\/synthetic_lethality$/);
    expect(url).not.toMatch(/guidance/);
    const body = JSON.parse(init.body);
    expect(body.mutations.map((m) => m.gene)).toEqual(['MBD4', 'BRCA2', 'TP53']);
    expect(body.mutations[0].hgvs_p).toBe('p.K431Nfs*54');
    expect(body.mutations[0].consequence).toBe('frameshift_variant');
  });

  it('does not invent drug names when backend returns empty recommended_drugs', async () => {
    vi.stubGlobal(
      'fetch',
      vi.fn().mockResolvedValue(
        jsonResponse({
          synthetic_lethality_detected: true,
          suggested_therapy: 'platinum',
          broken_pathways: ['BER'],
          essential_pathways: ['HR'],
          recommended_drugs: [],
        }),
      ),
    );

    const { result } = renderHook(() => useSyntheticLethality());
    await act(async () => {
      await result.current.analyzeSL(PROFILE);
    });

    expect(result.current.error).toBeNull();
    expect(result.current.slResult.recommended_drugs).toEqual([]);
    expect(JSON.stringify(result.current.slResult)).not.toMatch(FORBIDDEN);
  });

  it('treats a missing recommended_drugs field as an empty list', async () => {
    vi.stubGlobal('fetch', vi.fn().mockResolvedValue(jsonResponse({ synthetic_lethality_detected: false })));
    const { result } = renderHook(() => useSyntheticLethality());
    await act(async () => {
      await result.current.analyzeSL(PROFILE);
    });
    expect(result.current.slResult.recommended_drugs).toEqual([]);
  });
});

describe('useSyntheticLethality (component hook)', () => {
  beforeEach(() => {
    vi.spyOn(console, 'error').mockImplementation(() => {});
  });
  afterEach(() => {
    vi.restoreAllMocks();
    vi.unstubAllGlobals();
  });

  it('hits the agents endpoint and returns no therapies when backend has none', async () => {
    const fetchMock = vi.fn().mockResolvedValue(
      jsonResponse({
        suggested_therapy: 'platinum',
        essentiality_report: [{ gene: 'MBD4', result: { essentiality_score: 0.9, flags: { frameshift: true } } }],
        recommended_drugs: [],
      }),
    );
    vi.stubGlobal('fetch', fetchMock);

    const { result } = renderHook(() =>
      useComponentSL({
        disease: 'ovarian_cancer',
        mutations: [{ gene: 'MBD4', hgvs_p: 'p.K431Nfs*54' }, { gene: 'TP53', hgvs_p: 'p.R175H' }],
      }),
    );
    let out;
    await act(async () => {
      out = await result.current.analyze();
    });

    expect(fetchMock.mock.calls[0][0]).toMatch(/\/api\/agents\/synthetic_lethality$/);
    expect(out.recommended_therapies).toEqual([]);
    expect(JSON.stringify(out.recommended_therapies)).not.toMatch(FORBIDDEN);
  });

  it('maps only backend-supplied drugs', () => {
    const rows = normalizeRecommendedDrugs({
      recommended_drugs: [{ drug_name: 'DrugFromBackend', confidence: 0.5, matrix_axis: 'parp_inhibitors' }, {}],
    });
    expect(rows).toHaveLength(1);
    expect(rows[0].drug).toBe('DrugFromBackend');
    expect(rows[0].target).toBe('parp_inhibitors');
    expect(rows[0].fda_approved).toBeNull();
  });
});
