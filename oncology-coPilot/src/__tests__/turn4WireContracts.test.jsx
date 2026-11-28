import React from 'react';
import { beforeEach, describe, expect, it, vi } from 'vitest';
import { render, screen, waitFor, fireEvent, act } from '@testing-library/react';
import { MemoryRouter } from 'react-router-dom';
import { QueryClient, QueryClientProvider } from '@tanstack/react-query';
import TherapyFitV4Section from '../components/therapy-fit/TherapyFitV4Section';
import TumorBoardPgxPanel, { cpicDrugForGene } from '../components/tumor-board/TumorBoardPgxPanel';
import TumorBoardEvidencePanel from '../components/tumor-board/TumorBoardEvidencePanel';
import TumorBoardResistanceSlPanel from '../components/tumor-board/TumorBoardResistanceSlPanel';
import {
  buildMtbPacket,
  extractDiagnosisLabel,
} from '../components/tumor-board/tumorBoardHelpers';
import PatientStrategyBoard from '../pages/ayesha/PatientStrategyBoard';
import * as patientApi from '../lib/patientApi';

function renderWithProviders(ui) {
  const client = new QueryClient({
    defaultOptions: { queries: { retry: false } },
  });
  return render(
    <QueryClientProvider client={client}>
      <MemoryRouter>{ui}</MemoryRouter>
    </QueryClientProvider>,
  );
}

const LIVE_V4 = {
  patient_8d_vector: {
    d1_ddr_rs: 0.8,
    d2_hibernation_sen: 0.72,
    d3_rtk_egfr_addiction: 0.1,
    d4_ras_raf_oncogenic: 0.2,
    d5_io_effector: 0.05,
    d6_stroma_myeloid_barrier: 0.4,
    d7_surface_adc_payload: 0.15,
    d8_angio_metabolic_safety: 0.25,
  },
  tier_completeness: {
    tier1_dna_present: true,
    tier2_rna_present: true,
    tier3_kinetics_present: false,
  },
  artifact_locks: {
    'crispro_8d_bilinear_decoder_v2.json':
      '189b112a546c70e0d0c07a6983d41329323ebd57b9ae23e164f563b27139a571',
  },
  ranked_drugs: [
    {
      rank: 1,
      drug_name: 'Navitoclax + Alisertib',
      drug_class: 'BCL2 / AURKA',
      door: 'Door-2',
      fda_approved: false,
      calibrated_response_prob: 0.81,
      oof_head_auroc: 0.79,
      evidence_summary: 'Door-2 dormancy program with BCL2L1 / AURKA co-dependency.',
      statistical_receipts: { p_kill_v2: 0.812, h_plus_v2: 0.724 },
      moa_description: 'BCL-xL + Aurora A dual blockade',
    },
  ],
  blacklisted_drugs: [],
  door_state: 'Door-2',
  two_door_arbiter_receipt: { winner: 'Door-2' },
};

vi.mock('../lib/patientApi', async () => {
  const actual = await vi.importActual('../lib/patientApi');
  return {
    ...actual,
    fetchPatientRoster: vi.fn(async () => ({
      roster: [
        { id: 'PT-0041', name: 'AK' },
        { id: 'PT-0112', name: 'Door2' },
        { id: 'PT-0055', name: 'CRC-DPYD' },
      ],
      error: null,
    })),
    fetchPatientChart: vi.fn(async (id) => ({
      patient_id: id,
      cancer_type: id === 'PT-0055' ? 'colorectal' : 'ovarian_hgs',
      stage: 'IV',
      diagnosis:
        id === 'PT-0055'
          ? { primary: 'Colorectal Adenocarcinoma', stage: 'IV' }
          : { primary: 'High-Grade Serous Ovarian Carcinoma', stage: 'IVB' },
      germline_variants: id === 'PT-0055' ? [{ gene: 'DPYD', variant: '*2A' }] : [],
      tumor_context: {
        somatic_mutations: [{ gene: 'TP53', hgvs_p: 'p.R175H' }],
        hrd_score: null,
      },
      biomarkers: { msi_status: 'MSS' },
    })),
    scoreTherapyFitV4: vi.fn(async () => LIVE_V4),
    matchTrials: vi.fn(async () => ({
      trials: [{ nct_id: 'NCT00000001', title: 'SL Trial', match_score: 0.9 }],
      source: 'match_patient',
      raw: {
        synthetic_lethality: {
          positive_partners: [
            {
              partner_gene: 'AURKA',
              mutated_gene: 'CCNE1',
              delta_dependency: -0.42,
              fdr: 0.01,
              n_mut: 12,
              n_wt: 80,
              axis: 'd2',
              scope: 'pan-cancer',
            },
          ],
        },
      },
    })),
    predictPatientResistance: vi.fn(async () => ({
      risk_level: 'LOW',
      probability: 0.2,
      confidence: 0.5,
      urgency: 'ROUTINE',
      signals_detected: [],
      alternatives: [],
    })),
    fetchPatientMonitoringPlan: vi.fn(async () => ({
      status: 'ok',
      ca125_monitoring: null,
      mrd_cadence: null,
    })),
    screenPatientPharmacogenes: vi.fn(async () => ({
      pgx_results: {
        '5-fluorouracil': {
          toxicity_tier: 'MODERATE',
          adjustment_factor: 0.5,
          contraindicated: false,
          alerts: [
            {
              severity: 'MODERATE',
              message: 'DPYD *2A heterozygous — 50% dose reduction',
            },
          ],
          recommendations: [{ recommendation: 'Reduce fluoropyrimidine dose 50%' }],
        },
      },
    })),
    fetchDosingGuidance: vi.fn(async ({ drug }) => ({
      drug,
      recommendations: [
        {
          adjustment_factor: 0.5,
          recommendation: `CPIC guidance for ${drug}`,
          cpic_level: 'A',
        },
      ],
    })),
    fetchDoctorCaseResolution: vi.fn(async () => ({
      ranked_options: [],
      vector_inputs_observed: ['ddr'],
      vector_inputs_missing: ['io'],
    })),
    searchAacrEvidence: vi.fn(async ({ query, collection }) => ({
      results: [{ title: `Hit for ${collection}`, score: 0.9, text: query }],
      query,
      collection,
    })),
    fetchTumorBoardDecisions: vi.fn(async () => ({ decisions: [] })),
    submitTumorBoardDecision: vi.fn(async () => ({
      status: 'recorded',
      decision: { decision_id: 'MTB-TEST' },
    })),
  };
});

vi.mock('../hooks/useTumorBoardBundle', () => ({
  useTumorBoardBundle: () => ({
    data: null,
    error: null,
    isLoading: false,
    isInitialLoading: false,
  }),
}));

vi.mock('../hooks/useAyeshaTherapyFitBundle', () => ({
  useAyeshaScenarios: () => ({ data: null, isLoading: false, error: null }),
}));

describe('Turn 4 wire contracts — live FastAPI shapes', () => {
  beforeEach(() => {
    vi.clearAllMocks();
  });

  it('TherapyFitV4Section renders drug_name, live tier_*_present chips, decoder SHA, and object receipts', async () => {
    render(<TherapyFitV4Section patientId="PT-0112" />);

    await waitFor(() => {
      expect(screen.getAllByText('Navitoclax + Alisertib').length).toBeGreaterThan(0);
    });
    expect(screen.getByText(/T1 Genomics: complete/i)).toBeTruthy();
    expect(screen.getByText(/T2 RNA: complete/i)).toBeTruthy();
    expect(screen.getByText(/T3 Kinetics: incomplete/i)).toBeTruthy();
    expect(screen.getByText(/p_kill_v2:\s*0\.812/)).toBeTruthy();
    expect(screen.getByText(/h_plus_v2:\s*0\.724/)).toBeTruthy();

    // SHA from artifact_locks['crispro_8d_bilinear_decoder_v2.json'] (ReceiptStrip + Door panel).
    expect(screen.getAllByText(/189b112a546c70e0/).length).toBeGreaterThan(0);
  });

  it('TumorBoardPgxPanel normalizes dict pgx_results and auto-probes 5-fluorouracil for DPYD', async () => {
    expect(cpicDrugForGene('DPYD', 'Bevacizumab')).toBe('5-fluorouracil');

    render(
      <TumorBoardPgxPanel
        patientChart={{
          patient_id: 'PT-0055',
          germline_variants: [{ gene: 'DPYD', variant: '*2A' }],
        }}
        topV4DrugNames={['Bevacizumab']}
      />,
    );

    await waitFor(() => {
      expect(screen.getByText('5-fluorouracil')).toBeTruthy();
    });
    expect(screen.getByText('MODERATE')).toBeTruthy();
    expect(screen.getByText(/DPYD \*2A heterozygous/i)).toBeTruthy();

    await waitFor(() => {
      expect(patientApi.fetchDosingGuidance).toHaveBeenCalled();
    });
    const doseCall = patientApi.fetchDosingGuidance.mock.calls[0][0];
    expect(doseCall.drug).toBe('5-fluorouracil');
    expect(doseCall.gene).toBe('DPYD');
  });

  it('extractDiagnosisLabel / buildMtbPacket never stringify diagnosis objects', () => {
    const chart = {
      patient_id: 'PT-0055',
      diagnosis: { primary: 'Colorectal Adenocarcinoma', stage: 'IV' },
    };
    expect(extractDiagnosisLabel(chart)).toBe('Colorectal Adenocarcinoma');
    const md = buildMtbPacket({
      patientId: 'PT-0055',
      attending: 'Dr. Test',
      therapy: 'Bevacizumab',
      patientChart: chart,
      v4Data: LIVE_V4,
      orderedTests: [],
      status: 'APPROVED_RUO',
    });
    expect(md).toContain('Colorectal Adenocarcinoma');
    expect(md).not.toContain('[object Object]');
  });

  it('TumorBoardEvidencePanel re-searches when Qdrant collection changes', async () => {
    render(
      <TumorBoardEvidencePanel
        patientChart={{
          patient_id: 'PT-0055',
          diagnosis: { primary: 'Colorectal Adenocarcinoma', stage: 'IV' },
        }}
        v4Data={LIVE_V4}
      />,
    );

    await waitFor(() => {
      expect(patientApi.searchAacrEvidence).toHaveBeenCalled();
    });
    const firstQuery = patientApi.searchAacrEvidence.mock.calls[0][0].query;
    expect(firstQuery).toContain('Colorectal Adenocarcinoma');
    expect(firstQuery).not.toContain('[object Object]');

    const select = screen.getByLabelText(/Collection/i);
    await act(async () => {
      fireEvent.mouseDown(select);
    });
    const option = await screen.findByRole('option', { name: /Trials multivec v2/i });
    await act(async () => {
      fireEvent.click(option);
    });

    await waitFor(() => {
      const calls = patientApi.searchAacrEvidence.mock.calls;
      const last = calls[calls.length - 1][0];
      expect(last.collection).toBe('crispro_trials_multivec_v2');
    });
  });

  it('PatientStrategyBoard eagerly loads matchTrials so Tab 2 shows SL partners without Tab 4', async () => {
    renderWithProviders(<PatientStrategyBoard patientId="PT-0112" />);

    await waitFor(() => {
      expect(patientApi.matchTrials).toHaveBeenCalled();
    });

    const tab2 = await screen.findByRole('tab', { name: /Resistance/i });
    await act(async () => {
      fireEvent.click(tab2);
    });

    await waitFor(() => {
      expect(screen.getByText('AURKA')).toBeTruthy();
    });
    expect(screen.getByText('CCNE1')).toBeTruthy();
  });

  it('fetchDoctorCaseResolution posts list|null counterfactual_vector_patches (never {})', async () => {
    const actual = await vi.importActual('../lib/patientApi');
    const prevFetch = global.fetch;
    global.fetch = vi.fn(async () => ({
      ok: true,
      json: async () => ({ ranked_options: [] }),
      text: async () => '',
    }));
    try {
      // No patches → null (PatientProfileContract Optional[List[Dict]] — never {})
      await actual.fetchDoctorCaseResolution({
        disease: 'hgsoc',
        mechanismVector: { ddr: 0.7 },
        testedAxes: ['ddr'],
      });
      expect(global.fetch).toHaveBeenCalled();
      let [, init] = global.fetch.mock.calls[0];
      let body = JSON.parse(init.body);
      expect(body.counterfactual_vector_patches).toBeNull();
      expect(body.counterfactual_vector_patches).not.toEqual({});
      expect(body).not.toHaveProperty('counterfactual_patches');

      // Named scenario map → List[Dict]
      global.fetch.mockClear();
      await actual.fetchDoctorCaseResolution({
        disease: 'hgsoc',
        mechanismVector: { ddr: 0.7 },
        testedAxes: ['ddr'],
        counterfactualPatches: { if_tmb_high_io: { io: 0.85 } },
      });
      [, init] = global.fetch.mock.calls[0];
      body = JSON.parse(init.body);
      expect(body.counterfactual_vector_patches).toEqual([{ io: 0.85 }]);

      // Flat vector patch → wrapped as single-element list
      global.fetch.mockClear();
      await actual.fetchDoctorCaseResolution({
        disease: 'hgsoc',
        mechanismVector: { ddr: 0.8 },
        testedAxes: ['ddr'],
        counterfactualPatches: { ddr: 0.2 },
      });
      [, init] = global.fetch.mock.calls[0];
      body = JSON.parse(init.body);
      expect(body.counterfactual_vector_patches).toEqual([{ ddr: 0.2 }]);
    } finally {
      global.fetch = prevFetch;
    }
  });

  it('NGS_FIXTURES.ccne1_mesenchymal expression clears GSE165897 Door-2 cutoffs', async () => {
    const { NGS_FIXTURES } = await import('../components/ehr/ChartQuickIntake');
    const expr = NGS_FIXTURES.ccne1_mesenchymal.report.expression;
    expect(expr.post_H_clean).toBeGreaterThan(1.0);
    expect(expr.post_S_sen).toBeGreaterThan(1.5);
    expect(expr.door2_dormancy_score).toBeGreaterThanOrEqual(1.5);
  });

  it('TumorBoardResistanceSlPanel reads top-level synthetic_lethality partners', () => {
    render(
      <TumorBoardResistanceSlPanel
        patientChart={{ patient_id: 'PT-0112' }}
        trialsPayload={{
          source: 'match_patient',
          raw: {
            synthetic_lethality: {
              positive_partners: [
                { partner_gene: 'WEE1', mutated_gene: 'TP53', delta_dependency: -0.3 },
              ],
            },
          },
        }}
      />,
    );
    expect(screen.getByText('WEE1')).toBeTruthy();
  });
});
