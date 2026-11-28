import React from 'react';
import { beforeEach, describe, expect, it, vi } from 'vitest';
import { render, screen, waitFor, fireEvent, act, within } from '@testing-library/react';
import { MemoryRouter } from 'react-router-dom';
import { QueryClient, QueryClientProvider } from '@tanstack/react-query';
import MatrixRegimenHazardPanel from '../components/tumor-board/MatrixRegimenHazardPanel';
import UniversalTrialsRankerPanel from '../components/tumor-board/UniversalTrialsRankerPanel';
import Ca125KineticsTrajectoryCard from '../components/tumor-board/Ca125KineticsTrajectoryCard';
import ImmunotherapyArbiterPanel from '../components/tumor-board/ImmunotherapyArbiterPanel';
import { buildClinicalMtbPacketMarkdown } from '../components/tumor-board/tumorBoardHelpers';
import OverviewColumn from '../components/dashboard/command/OverviewColumn';
import TriageListItem from '../components/dashboard/priorities/TriageListItem';
import Navbar from '../components/Navbar';
import { moatNavigationItems, getNavigationForPersona } from '../constants/moatNavigation';
import PatientStrategyBoard from '../pages/ayesha/PatientStrategyBoard';
import * as patientApi from '../lib/patientApi';

vi.mock('../context/AuthContext', () => ({
  useAuth: () => ({ user: { email: 'doc@test.com' }, signOut: vi.fn() }),
}));

const personaState = { persona: 'oncologist', setPersona: vi.fn() };
vi.mock('../context/PersonaContext', () => ({
  usePersona: () => ({
    persona: personaState.persona,
    setPersona: personaState.setPersona,
    setPersonaOverride: personaState.setPersona,
  }),
}));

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
  cancer_type: 'ovarian_cancer_hgs',
  active_door: 'Door-1',
  ranked_drugs: [
    {
      rank: 1,
      drug_name: 'Gemcitabine + Carboplatin (Bevacizumab Gate: NOT_ASSESSABLE_MISSING_INPUT)',
      calibrated_response_prob: 0.81,
    },
  ],
  blacklisted_drugs: [{ drug_name: 'Olaparib' }],
  door_state: 'Door-1',
  parp_falsification_gate: false,
  decoder_artifact_sha256: 'abc123',
  engine_version: 'v4.2.1',
};

const REGIMEN_HAZARD = {
  success: true,
  patient_id: 'PT-0041',
  regimen_mode: 'combination',
  drug_names: ['Gemcitabine', 'Carboplatin'],
  regimen_hazard: {
    assessed: true,
    regimen_mode: 'combination',
    canonical_drugs_evaluated: ['gemcitabine', 'carboplatin'],
    selected_drugs: ['gemcitabine', 'carboplatin'],
    h_plus: 1.86867,
    h_minus: 0.00097,
    p_kill: 0.82988,
    g_contra: 0.99918,
    per_drug_hazards: {
      gemcitabine: {
        assessed: true,
        h_plus: 1.08665,
        h_minus: 0.0,
        max_contradiction: 0.0,
        g_contra: 1.0,
        p_kill: 0.64382,
      },
    },
    genomic_bin_contributions: {
      gemcitabine: {
        'chr3:64': {
          winning_alteration: 'MBD4:LOF',
          effective_delta_plus: 1.08665,
          lfsr: 0.00001,
        },
      },
    },
  },
  per_drug_empirical_matrix: {
    Gemcitabine: {
      tier_used: 'TIER_A_SL_ML',
      support_score: 0.9514,
      contradiction_score: 0.0,
      net_signal: 0.9514,
      confidence_cap: 0.95,
      badges: ['SL-Detected', 'TierA-SL-ML'],
      rationale_notes: ['Tier A S2-ML (loao_heldout): MBD4:LOF -> Gemcitabine score=0.951 (weight=1.00)'],
    },
  },
  ruo: true,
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
      mrn: `MRN-${id}`,
      name: id,
      cancer_type: id === 'PT-0041' ? 'ovarian_cancer_hgs' : 'breast_cancer',
      stage: 'IV',
      somatic_mutations: [{ gene: 'BRCA1', hgvs_p: 'p.E23Vfs*17' }],
      germline_variants: [{ gene: 'MBD4', hgvs_p: 'p.K431Nfs*54' }],
      tumor_context: { msi: { status: 'MSS' }, tmb: { value: 8 } },
    })),
    fetchTherapyFitV4: vi.fn(async () => ({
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
      cancer_type: 'ovarian_cancer_hgs',
      active_door: 'Door-1',
      ranked_drugs: [
        {
          rank: 1,
          drug_name: 'Gemcitabine + Carboplatin (Bevacizumab Gate: NOT_ASSESSABLE_MISSING_INPUT)',
          calibrated_response_prob: 0.81,
        },
      ],
      blacklisted_drugs: [{ drug_name: 'Olaparib' }],
      door_state: 'Door-1',
      parp_falsification_gate: false,
      decoder_artifact_sha256: 'abc123',
      engine_version: 'v4.2.1',
    })),
    evaluatePatientRegimenHazard: vi.fn(async () => ({
      success: true,
      patient_id: 'PT-0041',
      regimen_mode: 'combination',
      drug_names: ['Gemcitabine', 'Carboplatin'],
      regimen_hazard: {
        assessed: true,
        regimen_mode: 'combination',
        canonical_drugs_evaluated: ['gemcitabine', 'carboplatin'],
        selected_drugs: ['gemcitabine', 'carboplatin'],
        h_plus: 1.86867,
        h_minus: 0.00097,
        p_kill: 0.82988,
        g_contra: 0.99918,
        per_drug_hazards: {
          gemcitabine: {
            assessed: true,
            h_plus: 1.08665,
            h_minus: 0.0,
            max_contradiction: 0.0,
            g_contra: 1.0,
            p_kill: 0.64382,
          },
        },
        genomic_bin_contributions: {
          gemcitabine: {
            'chr3:64': {
              winning_alteration: 'MBD4:LOF',
              effective_delta_plus: 1.08665,
              lfsr: 0.00001,
            },
          },
        },
      },
      per_drug_empirical_matrix: {
        Gemcitabine: {
          tier_used: 'TIER_A_SL_ML',
          support_score: 0.9514,
          contradiction_score: 0.0,
          net_signal: 0.9514,
          confidence_cap: 0.95,
          badges: ['SL-Detected', 'TierA-SL-ML'],
          rationale_notes: ['Tier A S2-ML (loao_heldout): MBD4:LOF -> Gemcitabine score=0.951 (weight=1.00)'],
        },
      },
      ruo: true,
    })),
    fetchBilinearTrialsMoa: vi.fn(async () => ({
      trials: {
        status: 'ok',
        engine: 'moa_609_signed8d_v2_bilinear',
        ranked: [
          {
            nct_id: 'NCT09999999',
            title: 'Bilinear Door-gated trial',
            match_score: 0.91,
            overall_status: 'RECRUITING',
            matched_targeted_drivers: ['d1_ddr_rs'],
          },
        ],
      },
      ranked: [
        {
          nct_id: 'NCT09999999',
          title: 'Bilinear Door-gated trial',
          match_score: 0.91,
          overall_status: 'RECRUITING',
          matched_targeted_drivers: ['d1_ddr_rs'],
        },
      ],
      engine: 'moa_609_signed8d_v2_bilinear',
    })),
    fetchPathATrialMatches: vi.fn(async () => ({
      status: 'success',
      matches: [
        {
          trial_id: 'NCT08888888',
          fit_score: 0.77,
          primary_moa: 'PARP',
          title: 'PATH-A SL trial',
          overlapping_axes: ['DDR'],
          sl_corroborated: true,
          sl_corroboration: { partners: ['PARP1', 'BRCA1'] },
        },
      ],
      synthetic_lethality: { status: 'ok', genes_analyzed: ['BRCA1'], vulnerability_axes: ['DDR'] },
    })),
    fetchPatientCa125History: vi.fn(async () => ({
      patient_id: 'PT-0041',
      ca125_current: 1800,
      ca125_baseline: 2842,
      kelim_k: 0.85,
      kelim_category: 'unfavorable',
      history: [
        { date: '2025-01-01', value: 2842, cycle: 0 },
        { date: '2025-01-22', value: 1800, cycle: 1 },
      ],
      count: 2,
    })),
    recordPatientCa125Draw: vi.fn(async () => ({ ok: true })),
    scoreImmunotherapyArbiter: vi.fn(async () => ({
      specimen: 'ici_tumor_biopsy',
      mode: 'single_cell',
      TCF7_TOX_count_ratio: 3.0,
      formula: 'n_TCF7_positive / n_TOX_positive',
      ruo_disclaimer: 'Research Use Only (RUO): Immunotherapy arbiter is not clinical advice.',
    })),
    saveTrialToWorkflow: vi.fn(async () => ({ ok: true })),
    fetchDoctorCaseResolution: vi.fn(async () => ({ patches: null })),
    submitTumorBoardDecision: vi.fn(async () => ({ ok: true })),
    fetchTumorBoardDecisions: vi.fn(async () => ({ decisions: [] })),
    fetchAyeshaTrialsSearch: vi.fn(async () => ({ trials: [] })),
    matchTrials: vi.fn(async () => ({ trials: [] })),
    fetchPgxScreen: vi.fn(async () => ({ pgx_results: {} })),
    fetchCpicGuidance: vi.fn(async () => ({ recommendations: [] })),
    searchQdrantEvidence: vi.fn(async () => ({ hits: [] })),
  };
});

function renderWithProviders(ui, { route = '/' } = {}) {
  const client = new QueryClient({
    defaultOptions: { queries: { retry: false } },
  });
  return render(
    <QueryClientProvider client={client}>
      <MemoryRouter initialEntries={[route]}>{ui}</MemoryRouter>
    </QueryClientProvider>,
  );
}

describe('Turn 6 D1 — MatrixRegimenHazardPanel', () => {
  beforeEach(() => {
    vi.clearAllMocks();
  });

  it('auto-derives Gemcitabine/Carboplatin and renders Noisy-OR KPIs from live contract', async () => {
    const onResult = vi.fn();
    await act(async () => {
      renderWithProviders(
        <MatrixRegimenHazardPanel
          patientId="PT-0041"
          v4Result={LIVE_V4}
          onResult={onResult}
        />,
      );
    });
    expect(screen.getByTestId('matrix-regimen-hazard-panel')).toBeInTheDocument();
    await waitFor(() => {
      expect(patientApi.evaluatePatientRegimenHazard).toHaveBeenCalledWith(
        'PT-0041',
        expect.objectContaining({
          drugNames: ['Gemcitabine', 'Carboplatin'],
          regimenMode: 'combination',
          useSequenceSignal: true,
        }),
      );
    });
    expect(screen.getAllByText(/0\.8299/).length).toBeGreaterThan(0);
    expect(screen.getAllByText(/TIER_A_SL_ML/).length).toBeGreaterThan(0);
    expect(screen.getAllByText(/chr3:64/).length).toBeGreaterThan(0);
    expect(screen.getAllByText(/MBD4:LOF/).length).toBeGreaterThan(0);
    expect(onResult).toHaveBeenCalledWith(expect.objectContaining({ success: true }));
  });

  it('splitRegimenDrugTokens + deriveDefaultRegimenDrugNames helpers', () => {
    expect(patientApi.splitRegimenDrugTokens('Gemcitabine + Carboplatin')).toEqual([
      'Gemcitabine',
      'Carboplatin',
    ]);
    // Live v4 labels include parenthetical gate/code annotations — strip before split.
    expect(
      patientApi.splitRegimenDrugTokens(
        'Gemcitabine + Carboplatin (Bevacizumab Gate: NOT_ASSESSABLE_MISSING_INPUT)',
      ),
    ).toEqual(['Gemcitabine', 'Carboplatin']);
    expect(patientApi.splitRegimenDrugTokens('Ceralasertib (AZD6738)')).toEqual(['Ceralasertib']);
    expect(patientApi.deriveDefaultRegimenDrugNames(LIVE_V4)).toEqual([
      'Gemcitabine',
      'Carboplatin',
    ]);
  });
});

describe('Turn 6 D2 — Universal trials for non-AK patients', () => {
  beforeEach(() => {
    vi.clearAllMocks();
  });

  it('loads bilinear + PATH-A for PT-0112 (not Ayesha-only)', async () => {
    const chart = {
      patient_id: 'PT-0112',
      cancer_type: 'breast_cancer',
      somatic_mutations: [{ gene: 'BRCA1', hgvs_p: 'p.E23Vfs*17' }],
      germline_variants: [],
    };
    await act(async () => {
      renderWithProviders(
        <UniversalTrialsRankerPanel
          patientId="PT-0112"
          chart={chart}
          v4Result={LIVE_V4}
          selectedTrialsForMtb={[]}
          onQueueForMtb={vi.fn()}
        />,
      );
    });
    await waitFor(() => {
      expect(patientApi.fetchBilinearTrialsMoa).toHaveBeenCalled();
      expect(patientApi.fetchPathATrialMatches).toHaveBeenCalled();
    });
    const bilinearCall = patientApi.fetchBilinearTrialsMoa.mock.calls[0][0];
    expect(bilinearCall.patient8d).toEqual(LIVE_V4.patient_8d_vector);
    expect(bilinearCall.patient8d.d1_ddr_rs).toBe(0.8);
    expect(bilinearCall.patient8d.ddr).toBeUndefined();

    expect(screen.getByTestId('universal-trials-ranker-panel')).toBeInTheDocument();
    expect(await screen.findByText(/NCT09999999/)).toBeInTheDocument();
    expect(screen.getAllByText(/SL-Corroborated/i).length).toBeGreaterThan(0);
    expect(screen.getByText(/NCT08888888/)).toBeInTheDocument();
    expect(screen.getByText(/PARP1/)).toBeInTheDocument();
  });

  it('loads bilinear + PATH-A for PT-0055', async () => {
    await act(async () => {
      renderWithProviders(
        <UniversalTrialsRankerPanel
          patientId="PT-0055"
          chart={{ patient_id: 'PT-0055', cancer_type: 'colorectal', somatic_mutations: [] }}
          v4Result={LIVE_V4}
        />,
      );
    });
    await waitFor(() => {
      expect(patientApi.fetchBilinearTrialsMoa).toHaveBeenCalled();
      expect(patientApi.fetchPathATrialMatches).toHaveBeenCalled();
    });
  });

  it('isAyeshaPatient only matches AK / PT-0041', () => {
    expect(patientApi.isAyeshaPatient('PT-0041')).toBe(true);
    expect(patientApi.isAyeshaPatient('PT-0112')).toBe(false);
    expect(patientApi.isAyeshaPatient('PT-0055')).toBe(false);
  });
});

describe('Turn 6 D3 — CA-125 + Immunotherapy Arbiter', () => {
  beforeEach(() => {
    vi.clearAllMocks();
  });

  it('renders CA-125 kinetics with KELIM unfavorable badge', async () => {
    await act(async () => {
      renderWithProviders(
        <Ca125KineticsTrajectoryCard
          patientId="PT-0041"
          patientChart={{ cancer_type: 'ovarian_cancer_hgs' }}
        />,
      );
    });
    expect(await screen.findByTestId('ca125-kinetics-card')).toBeInTheDocument();
    expect(screen.getByText(/unfavorable/i)).toBeInTheDocument();
    expect(patientApi.fetchPatientCa125History).toHaveBeenCalledWith('PT-0041');
  });

  it('scores ICI single-cell compartment and shows RUO disclaimer', async () => {
    await act(async () => {
      renderWithProviders(<ImmunotherapyArbiterPanel />);
    });
    expect(screen.getByTestId('immunotherapy-arbiter-panel')).toBeInTheDocument();
    fireEvent.click(screen.getByRole('button', { name: /Evaluate Compartment/i }));
    await waitFor(() => {
      expect(patientApi.scoreImmunotherapyArbiter).toHaveBeenCalledWith(
        expect.objectContaining({
          specimen: 'ici_tumor_biopsy',
          mode: 'single_cell',
          n_TCF7_positive: 12,
          n_TOX_positive: 4,
        }),
      );
    });
    expect(await screen.findByText(/Research Use Only \(RUO\): Immunotherapy arbiter/i)).toBeInTheDocument();
    expect(screen.getAllByText(/TCF7_TOX_count_ratio/i).length).toBeGreaterThan(0);
  });
});

describe('Turn 6 D4 — Portal split + live dashboard', () => {
  it('strips oncologist from AK personal nav items', () => {
    const akNames = [
      'ayesha-trials',
      'ayesha-dossiers',
      'ayesha-digital-twin',
      'ayesha-complete-care',
      'ayesha-therapy-fit',
      'ayesha-tumor-board',
      'ayesha-holistic-scoring',
      'ayesha-tests-unlocks-legacy',
      'ayesha-journey-profile',
    ];
    for (const name of akNames) {
      const item = moatNavigationItems.find((n) => n.name === name);
      expect(item, name).toBeTruthy();
      expect(item.personas).not.toContain('oncologist');
    }
    const oncologistNav = getNavigationForPersona('oncologist').map((n) => n.name);
    expect(oncologistNav).toContain('population-triage');
    expect(oncologistNav).toContain('medical-records');
    expect(oncologistNav).toContain('molecular-tumor-board');
    expect(oncologistNav).toContain('dosing-guidance');
    expect(oncologistNav).not.toContain('ayesha-trials');
  });

  it('renders Navbar portal-mode-switcher', () => {
    renderWithProviders(<Navbar />);
    expect(screen.getByTestId('portal-mode-switcher')).toBeInTheDocument();
    expect(screen.getByText(/Physician \/ MTB Portal/i)).toBeInTheDocument();
    expect(screen.getByText(/Patient Portal \(AK\)/i)).toBeInTheDocument();
    expect(screen.getByText(/Research Mode/i)).toBeInTheDocument();
  });

  it('OverviewColumn shows live KPI cards (no mock patients)', () => {
    renderWithProviders(
      <OverviewColumn
        triageData={[
          {
            patient_id: 'PT-0041',
            risk: 'High',
            pgx_alert_count: 2,
            mtb_signed: true,
          },
          { patient_id: 'PT-0112', risk: 'Critical', pgx_alert_count: 0, mtb_signed: false },
        ]}
        flowData={[]}
        riskData={[]}
        mutationData={[]}
      />,
    );
    expect(screen.getByText('EMR Cohort Size')).toBeInTheDocument();
    expect(screen.getByText('Critical/High Triage')).toBeInTheDocument();
    expect(screen.queryByText(/PAT78901/)).not.toBeInTheDocument();
    expect(screen.queryByText(/AR-V7/)).not.toBeInTheDocument();
  });

  it('TriageListItem deep-links to Tumor Board and EMR Chart', () => {
    renderWithProviders(
      <TriageListItem
        item={{
          patient_id: 'PT-0112',
          name: 'Door2',
          mrn: 'MRN-112',
          cancer_type: 'breast',
          door_hint: 'Door-2',
          pgx_alert_count: 1,
          mtb_signed: false,
          risk: 'High',
          summary: 'Live EMR triage',
        }}
      />,
    );
    const item = screen.getByTestId('triage-list-item');
    expect(within(item).getByText('PT-0112')).toBeInTheDocument();
    expect(within(item).getByText(/Door: Door-2/)).toBeInTheDocument();
    expect(within(item).getByText(/PGx alerts: 1/)).toBeInTheDocument();
    const tb = within(item).getByText(/Open Tumor Board/i).closest('a');
    const emr = within(item).getByText(/EMR Chart/i).closest('a');
    expect(tb.getAttribute('href')).toContain('/hospital/tumor-board?patientId=PT-0112');
    expect(emr.getAttribute('href')).toContain('/medical-records/PT-0112');
  });
});

describe('Turn 6 D5 — Clinical MTB packet markdown', () => {
  it('buildClinicalMtbPacketMarkdown includes live backend-verified fields only', () => {
    const md = buildClinicalMtbPacketMarkdown({
      patientId: 'PT-0041',
      patientChart: {
        mrn: 'MRN-41',
        name: 'AK',
        cancer_type: 'ovarian',
        stage: 'IVB',
        // Duplicate TP53 across chart + tumor_context — packet must dedup.
        somatic_mutations: [{ gene: 'TP53', hgvs_p: 'p.R175H' }],
        tumor_context: {
          somatic_mutations: [{ gene: 'TP53', hgvs_p: 'p.R175H' }],
        },
        germline_variants: [{ gene: 'MBD4', hgvs_p: 'p.K431Nfs*54' }],
      },
      v4Data: LIVE_V4,
      regimenHazardResult: REGIMEN_HAZARD,
      bilinearTrials: {
        ranked: [{ nct_id: 'NCT09999999', title: 'Bilinear' }],
      },
      pathATrials: {
        matches: [{ trial_id: 'NCT08888888', fit_score: 0.77, sl_corroborated: true }],
      },
      selectedTrialsForMtb: ['NCT09999999'],
      decisions: [{ status: 'approved', therapy: 'Gemcitabine + Carboplatin' }],
      // Snake-case decision object (live sign-off payload shape).
      decision: {
        attending_physician: 'Dr. Test',
        selected_therapy: 'Gemcitabine + Carboplatin',
        selected_trial_nct: 'NCT09999999',
        rationale: 'Bilateral Noisy-OR supports combination',
        consensus_status: 'approved',
        door_state: 'Door-1',
      },
    });
    expect(md).toContain('# Clinical Molecular Tumor Board Packet (RUO)');
    expect(md).toContain('PT-0041');
    expect(md).toContain('MRN-41');
    expect(md).toContain('d1_ddr_rs');
    expect(md).toContain('p_kill');
    expect(md).toContain('0.8299'); // toFixed(4) of live 0.82988
    expect(md).toContain('decoder / engine: abc123');
    expect(md).toContain('Dr. Test');
    expect(md).toContain('NCT09999999');
    expect(md).toContain('NCT08888888');
    expect(md).toContain('Research Use Only');
    expect(md).not.toContain('undefined');
    // Dedup: TP53 p.R175H appears once in somatic section.
    const somaticSection = md.split('## Germline variants')[0];
    expect((somaticSection.match(/TP53 p\.R175H/g) || []).length).toBe(1);
  });

  it('reads decoder SHA from artifact_locks[crispro_8d_bilinear_decoder_v2.json]', () => {
    const md = buildClinicalMtbPacketMarkdown({
      patientId: 'PT-0041',
      v4Data: {
        artifact_locks: {
          'crispro_8d_bilinear_decoder_v2.json':
            '189b112a546c70e0d0c07a6983d41329323ebd57b9ae23e164f563b27139a571',
        },
      },
    });
    expect(md).toContain('189b112a546c70e0');
  });
});

describe('Turn 6 — PatientStrategyBoard 6-tab workbench', () => {
  beforeEach(() => {
    vi.clearAllMocks();
  });

  it('renders six tabs including Trials and IO & CAR-T Arbiter', async () => {
    await act(async () => {
      renderWithProviders(<PatientStrategyBoard patientId="PT-0112" />);
    });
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
  });

  it('unwraps fetchPatientRoster { roster } object and populates Quick-switch options', async () => {
    // Mock already returns REAL shape { roster, error } — not a bare array.
    await act(async () => {
      renderWithProviders(<PatientStrategyBoard patientId="PT-0112" />);
    });
    await waitFor(() => {
      expect(patientApi.fetchPatientRoster).toHaveBeenCalled();
    });
    const switcher = await screen.findByLabelText(/Quick-switch patient/i);
    expect(switcher).toBeInTheDocument();
    // Open the select to assert roster-derived MenuItems.
    await act(async () => {
      fireEvent.mouseDown(switcher);
    });
    await waitFor(() => {
      expect(screen.getByRole('option', { name: /PT-0041/ })).toBeInTheDocument();
      expect(screen.getByRole('option', { name: /PT-0112/ })).toBeInTheDocument();
      expect(screen.getByRole('option', { name: /PT-0055/ })).toBeInTheDocument();
    });
  });
});
