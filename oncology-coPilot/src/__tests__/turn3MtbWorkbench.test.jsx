import React from 'react';
import { beforeEach, describe, expect, it, vi } from 'vitest';
import { render, screen, waitFor, fireEvent, act } from '@testing-library/react';
import { MemoryRouter } from 'react-router-dom';
import { QueryClient, QueryClientProvider } from '@tanstack/react-query';
import DoorStateBlacklistPanel, { SIGNED_AXIS_8D } from '../components/therapy-fit/DoorStateBlacklistPanel';
import ChartQuickIntake, { NGS_FIXTURES } from '../components/ehr/ChartQuickIntake';
import PatientStrategyBoard from '../pages/ayesha/PatientStrategyBoard';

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
      germline_variants: id === 'PT-0055' ? [{ gene: 'DPYD', variant: '*2A' }] : [],
      tumor_context: { somatic_mutations: [{ gene: 'TP53', hgvs_p: 'p.R175H' }], hrd_score: null },
      biomarkers: { msi_status: 'MSS' },
    })),
    scoreTherapyFitV4: vi.fn(async () => ({
      patient_8d_vector: {
        d1_ddr_rs: 0.8,
        d2_hibernation_sen: 0.2,
        d3_rtk_egfr_addiction: 0.1,
        d4_ras_raf_oncogenic: 0.3,
        d5_io_effector: 0.05,
        d6_stroma_myeloid_barrier: 0.4,
        d7_surface_adc_payload: 0.15,
        d8_angio_metabolic_safety: 0.25,
      },
      tier_completeness: { tier1_genomics: true, tier2_rna: false, tier3_kinetics: false },
      ranked_drugs: [{ drug: 'Bevacizumab', calibrated_response_prob: 0.62, oof_head_auroc: 0.71 }],
      blacklisted_drugs: [],
      door_state: 'Door-1',
    })),
    matchTrials: vi.fn(async () => ({
      trials: [],
      source: 'match_patient',
      raw: { match_patient: { synthetic_lethality: { positive_partners: [] } } },
    })),
    predictPatientResistance: vi.fn(async () => ({
      risk_level: 'LOW',
      probability: 0.2,
      confidence: 0.5,
      urgency: 'ROUTINE',
      signals_detected: [],
      alternatives: [],
    })),
    fetchPatientMonitoringPlan: vi.fn(async () => ({ status: 'ok', ca125_monitoring: null, mrd_cadence: null })),
    screenPatientPharmacogenes: vi.fn(async () => ({ pgx_results: [], provenance: {} })),
    fetchDoctorCaseResolution: vi.fn(async () => ({
      ranked_options: [],
      vector_inputs_observed: ['ddr'],
      vector_inputs_missing: ['io'],
    })),
    searchAacrEvidence: vi.fn(async () => ({ results: [], query: 'x', collection: 'aacr_2026_units' })),
    fetchTumorBoardDecisions: vi.fn(async () => ({ decisions: [] })),
    submitTumorBoardDecision: vi.fn(async () => ({ status: 'recorded', decision: { decision_id: 'MTB-TEST' } })),
    ingestTumorNgsReport: vi.fn(async (payload) => ({
      tumor_context: { somatic_mutations: payload?.report_json?.somatic_mutations || [], source: 'ingest_ngs' },
      provenance: { platform: payload?.platform || 'FoundationOne_CDx' },
    })),
    updatePatientProfile: vi.fn(async (id, payload) => ({ patient_id: id, ...payload })),
    apiPost: vi.fn(async (path, body) => {
      if (String(path).includes('/api/tumor/quick_intake')) {
        return { tumor_context: { somatic_mutations: body?.somatic_mutations || [] } };
      }
      if (String(path).includes('/api/aacr_rag/search')) {
        return { results: [], query: body?.query, collection: body?.collection };
      }
      return {};
    }),
    apiPut: vi.fn(async (path, body) => ({ ...(body || {}), path })),
  };
});

vi.mock('../components/therapy-fit/TherapyFitV4Section', () => ({
  default: function MockTherapyFitV4() {
    return <div data-testid="mock-therapy-fit-v4">Therapy Fit v4 score</div>;
  },
}));

const mockBundleData = {
  sae_next_hit_trajectory: {
    v2_therapy_switch_hazards: {
      artifact_sha256: 'b0237d1651374eac65149aed10ab9165387a858c2b63318d9b43b3a30927840b',
      ber_gem_carbo_combo: { h_plus: 1.86867, p_kill: 0.82988 },
      reversion_atr_ceralasertib: { h_plus: 0.08843, p_kill: 0.08058 },
      reversion_wee1_adavosertib: { h_plus: 0.45495, p_kill: 0.3508 },
    },
  },
};

vi.mock('../hooks/useTumorBoardBundle', () => ({
  useTumorBoardBundle: ({ enabled }) => ({
    data: enabled ? mockBundleData : null,
    error: null,
    isLoading: false,
    isInitialLoading: false,
  }),
}));

vi.mock('../hooks/useAyeshaTherapyFitBundle', () => ({
  // PatientStrategyBoard destructures l2Scenarios/l3Scenarios directly (not react-query `data`).
  useAyeshaScenarios: () => ({
    l2Scenarios: [],
    l3Scenarios: [],
    loading: false,
    error: null,
  }),
}));

vi.mock('../components/tumor-board', async () => {
  const actual = await vi.importActual('../components/tumor-board');
  return {
    ...actual,
    TumorBoardEvidencePanel: () => <div data-testid="mock-evidence">Evidence</div>,
    TumorBoardPgxPanel: () => <div data-testid="mock-pgx">PGx</div>,
    TumorBoardSignOffPanel: () => <div data-testid="mock-signoff">SignOff</div>,
    MatrixRegimenHazardPanel: () => <div data-testid="matrix-regimen-hazard-panel">Hazard</div>,
    Ca125KineticsTrajectoryCard: () => <div data-testid="ca125-kinetics-card">CA125</div>,
    ImmunotherapyArbiterPanel: () => <div data-testid="immunotherapy-arbiter-panel">IO</div>,
    UniversalTrialsRankerPanel: () => <div data-testid="universal-trials-ranker-panel">UniversalTrials</div>,
  };
});

vi.mock('../components/ayesha/tumor-board/TumorBoardTrials', () => ({
  default: () => <div data-testid="mock-trials">Trials</div>,
}));

describe('SIGNED_AXIS_8D canonical keys', () => {
  it('exports the eight backend patient_8d_vector keys', () => {
    expect(SIGNED_AXIS_8D.map(([k]) => k)).toEqual([
      'd1_ddr_rs',
      'd2_hibernation_sen',
      'd3_rtk_egfr_addiction',
      'd4_ras_raf_oncogenic',
      'd5_io_effector',
      'd6_stroma_myeloid_barrier',
      'd7_surface_adc_payload',
      'd8_angio_metabolic_safety',
    ]);
  });

  it('renders all eight measured axes without false UNMEASURED on D3/D7/D8', () => {
    render(
      <DoorStateBlacklistPanel
        bundle={{
          patient_8d_vector: {
            d1_ddr_rs: 0.88,
            d2_hibernation_sen: -0.12,
            d3_rtk_egfr_addiction: 0.65,
            d4_ras_raf_oncogenic: 0,
            d5_io_effector: 0.2,
            d6_stroma_myeloid_barrier: 0.1,
            d7_surface_adc_payload: 0.4,
            d8_angio_metabolic_safety: -0.3,
          },
          blacklisted_drugs: [],
          ranked_drugs: [],
        }}
      />,
    );
    expect(screen.getByText(/D3 · RTK \/ EGFR \/ HER2 Addiction: 0\.650/)).toBeInTheDocument();
    expect(screen.getByText(/D7 · Surface ADC Target & Payload: 0\.400/)).toBeInTheDocument();
    expect(screen.getByText(/D8 · Angiogenesis \/ Metabolic \/ Safety: -0\.300/)).toBeInTheDocument();
    expect(screen.queryByText(/D3 .*UNMEASURED/i)).not.toBeInTheDocument();
    expect(screen.queryByText(/D7 .*UNMEASURED/i)).not.toBeInTheDocument();
    expect(screen.queryByText(/D8 .*UNMEASURED/i)).not.toBeInTheDocument();
  });
});

describe('PatientStrategyBoard 6-tab workbench', () => {
  it('renders all six MTB tabs for non-AK patients (PT-0112)', async () => {
    await act(async () => {
      renderWithProviders(<PatientStrategyBoard patientId="PT-0112" />);
    });
    expect(screen.getByText(/Molecular Tumor Board Workbench/i)).toBeInTheDocument();
    const tabs = screen.getAllByRole('tab');
    expect(tabs).toHaveLength(6);
    expect(tabs.map((t) => t.textContent)).toEqual([
      '1 · Therapy Fit v4 & Door/Gate',
      '2 · Trials & Case Resolution',
      '3 · Resistance & Monitoring',
      '4 · PGx Safety & CPIC',
      '5 · Evidence & MTB Sign-Off',
      '6 · IO & CAR-T Arbiter',
    ]);
    expect(screen.queryByText(/only available for PT-0041/i)).not.toBeInTheDocument();
  });

  it('renders all six MTB tabs for PT-0055', async () => {
    await act(async () => {
      renderWithProviders(<PatientStrategyBoard patientId="PT-0055" />);
    });
    expect(screen.getByText(/Molecular Tumor Board Workbench/i)).toBeInTheDocument();
    expect(screen.getAllByRole('tab')).toHaveLength(6);
    expect(screen.queryByText(/only available for PT-0041/i)).not.toBeInTheDocument();
  });

  it('passes real bundle into Tab 3 TumorBoardResistanceSlPanel for PT-0041 and renders v2_therapy_switch_hazards', async () => {
    await act(async () => {
      renderWithProviders(<PatientStrategyBoard patientId="PT-0041" />);
    });
    const tab3 = screen.getByRole('tab', { name: /3 · Resistance & Monitoring/i });
    await act(async () => {
      fireEvent.click(tab3);
    });
    await waitFor(() => {
      expect(screen.getByTestId('v2-therapy-switch-hazards')).toBeInTheDocument();
    });
    const wee1Row = screen.getByTestId('v2-hazard-reversion_wee1_adavosertib');
    expect(wee1Row.textContent).toMatch(/0\.455/);
    expect(wee1Row.textContent).toMatch(/0\.351/);
    expect(wee1Row.textContent).toMatch(/b0237d1651374eac/);
  });
});

describe('ChartQuickIntake Mode 2 NGS ingest', () => {
  beforeEach(() => {
    vi.clearAllMocks();
  });

  it('calls ingest_ngs then PUT patients with tumor_context + ngs_provenance', async () => {
    const patientApi = await import('../lib/patientApi');
    render(
      <ChartQuickIntake patientId="PT-0112" defaultCancerType="ovarian_hgs" />,
    );
    fireEvent.click(screen.getByRole('button', { name: /Open/i }));
    fireEvent.click(screen.getByRole('tab', { name: /Structured NGS/i }));
    fireEvent.click(screen.getByRole('button', { name: NGS_FIXTURES.ccne1_mesenchymal.label }));
    fireEvent.click(screen.getByRole('button', { name: /Ingest NGS & save to chart/i }));

    await waitFor(() => {
      expect(patientApi.ingestTumorNgsReport).toHaveBeenCalled();
    });
    await waitFor(() => {
      expect(patientApi.updatePatientProfile).toHaveBeenCalled();
    });
    const [, putPayload] = patientApi.updatePatientProfile.mock.calls.at(-1);
    expect(putPayload.tumor_context).toBeTruthy();
    expect(putPayload.ngs_provenance).toBeTruthy();
  });
});

describe('deriveDoctor8dVectorFromV4', () => {
  it('only marks measured axes as tested', async () => {
    const { deriveDoctor8dVectorFromV4 } = await vi.importActual('../lib/patientApi');
    const derived = deriveDoctor8dVectorFromV4(
      {
        patient_8d_vector: {
          d1_ddr_rs: 0.7,
          d2_hibernation_sen: null,
          d3_rtk_egfr_addiction: 0.2,
          d4_ras_raf_oncogenic: null,
          d5_io_effector: null,
          d6_stroma_myeloid_barrier: null,
          d7_surface_adc_payload: null,
          d8_angio_metabolic_safety: 0.1,
        },
      },
      { cancer_type: 'hgsoc', germline_variants: [] },
    );
    expect(derived.mechanismVector.ddr).toBe(0.7);
    expect(derived.mechanismVector.rss).toBe(0.7);
    expect(derived.mechanismVector.her2).toBe(0.2);
    expect(derived.mechanismVector.vegf).toBe(0.1);
    expect(derived.mechanismVector.efflux).toBeUndefined();
    expect(derived.testedAxes).toEqual(expect.arrayContaining(['ddr', 'rss', 'her2', 'vegf']));
    expect(derived.testedAxes).not.toContain('efflux');
    expect(derived.testedAxes).not.toContain('mapk');
  });
});
