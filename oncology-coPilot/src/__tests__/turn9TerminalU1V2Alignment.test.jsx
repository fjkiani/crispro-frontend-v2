import React from 'react';
import { beforeEach, describe, expect, it, vi } from 'vitest';
import { render, screen, waitFor, fireEvent } from '@testing-library/react';
import {
  buildTherapyFitV4Request,
  TERMINAL_U1_ARCHETYPE_PRESETS,
} from '../lib/patientApi';
import TherapyFitV4Section, {
  formatReceiptEntries,
} from '../components/therapy-fit/TherapyFitV4Section';
import MatrixRegimenHazardPanel from '../components/tumor-board/MatrixRegimenHazardPanel';
import TumorBoardResistanceSlPanel from '../components/tumor-board/TumorBoardResistanceSlPanel';
import * as patientApi from '../lib/patientApi';

const ARTIFACT_SHAS = {
  'crispro_8d_bilinear_decoder_v2.json':
    '189b112a546c70e0d0c07a6983d41329323ebd57b9ae23e164f563b27139a571',
  evo2_sae_dosage_v1:
    '413f2d67b53b9067f62569cf7362dcefcc812597aeac12435feadff68111fa0c',
  multigene_kill_v2:
    'b0237d1651374eac65149aed10ab9165387a858c2b63318d9b43b3a30927840b',
  empirical_matrix_v2:
    '5eb8028a569f25ee1cc1ee9205b7d05b96a3ba5d1425187a41c55899e611d9c6',
  adc_and_ras_two_door_empirical_v1:
    '92788d355742cf5e4a2d0f91ee34bafbc841333950efb7591cb7ceedbc896914',
};

const TERMINAL_U1_V4_RESPONSE = {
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
    tier2_rna_present: false,
    tier3_kinetics_present: false,
  },
  artifact_locks: { ...ARTIFACT_SHAS },
  parp_falsification_gate: {
    status: 'FALSIFIED',
    falsified: true,
    reason: 'EVO2_READING_FRAME_REVERSION_DETECTED',
  },
  ranked_drugs: [
    {
      rank: 1,
      drug_name: 'Ceralasertib',
      drug_class: 'ATR',
      calibrated_response_prob: 0.77,
      oof_head_auroc: 0.71,
      statistical_receipts: {
        h_plus_v2: 0.71,
        p_kill_v2: 0.66,
        contradiction_score_v2: 0.12,
        g_contra_v2: 0.08,
        sl_dosage_weights: { MBD4: 1.0, PDGFRA: 'excluded' },
        adc_3gate_operator: {
          gate1_mailbox_z: 0.4,
          gate2_bomb_index: 0.55,
          gate3_stromal_wall_penalty: 0.2,
          z_SLFN11_resid: -0.1,
        },
        noise_floor: 0.01,
        unused_metric_a: 0.02,
        unused_metric_b: 0.03,
        unused_metric_c: 0.04,
        unused_metric_d: 0.05,
      },
    },
  ],
  blacklisted_drugs: [],
  sae_next_hit_trajectory: {
    v2_therapy_switch_hazards: {
      ber_gem_carbo_combo: {
        h_plus: 0.55,
        p_kill: 0.48,
        artifact_sha256: ARTIFACT_SHAS.multigene_kill_v2,
      },
      reversion_atr_ceralasertib: {
        h_plus: 0.71,
        p_kill: 0.66,
        artifact_sha256: ARTIFACT_SHAS.empirical_matrix_v2,
      },
      reversion_wee1_adavosertib: {
        h_plus: 0.68,
        p_kill: 0.61,
        artifact_sha256: ARTIFACT_SHAS.empirical_matrix_v2,
      },
    },
  },
};

vi.mock('../lib/patientApi', async () => {
  const actual = await vi.importActual('../lib/patientApi');
  return {
    ...actual,
    fetchPatientChart: vi.fn(async (id) => ({
      patient_id: id,
      cancer_type: 'hgsoc',
      stage: 'IVB',
      tumor_context: {
        somatic_mutations: [
          {
            gene: 'MBD4',
            hgvs_p: 'p.K431Nfs*54',
            zygosity: 'homozygous',
            loh: true,
            vaf: 0.92,
            consequence: 'frameshift',
          },
        ],
        tumor_purity: 0.78,
        seq_scores: { s3: 0.4 },
        s3_score: 0.4,
        mbd4_lof: true,
      },
      biomarkers: { msi_status: 'MSS' },
    })),
    scoreTherapyFitV4: vi.fn(async () => TERMINAL_U1_V4_RESPONSE),
    evaluatePatientRegimenHazard: vi.fn(async () => ({
      regimen_hazard: {
        assessed: true,
        p_kill: 0.66,
        h_plus: 0.71,
        h_minus: 0.1,
        g_contra: 0.08,
        regimen_mode: 'combination',
      },
      classified_alterations: [
        {
          gene: 'BRCA1',
          hgvs_p: 'p.E23_V24delinsV',
          dosage_weight: 0.0,
          zygosity_weight: 0.5,
          verdict: 'CIS_READING_FRAME_REVERSION_RESTORES_ORF',
        },
        {
          gene: 'BRCA2',
          hgvs_p: 'p.K3326*',
          dosage_weight: 0.0,
          zygosity_weight: 0.25,
          verdict: 'BENIGN_CTERM_POLYMORPHIC_TRUNCATION_EXCLUDED',
        },
      ],
      per_drug_empirical_matrix: {},
      ruo: true,
    })),
    predictPatientResistance: vi.fn(async () => ({
      resistance_prediction: {
        risk_level: 'MEDIUM',
        probability: 0.55,
        confidence: 0.7,
        urgency: 'ELEVATED',
        signals_detected: [],
        escalation_triggers: [],
        alternatives: [],
      },
    })),
    fetchPatientMonitoringPlan: vi.fn(async () => ({ monitoring_plan: {} })),
    deriveDefaultRegimenDrugNames: vi.fn(() => ['Ceralasertib', 'Adavosertib']),
  };
});

describe('Turn 9 — TERMINAL U1 v2 FE alignment', () => {
  beforeEach(() => {
    vi.clearAllMocks();
  });

  describe('buildTherapyFitV4Request preserves v2 fields across archetypes', () => {
    const ARCHETYPE_IDS = ['1a', '1b', '2a', '2b', '3', '4'];

    it('exports all 6 TERMINAL_U1_ARCHETYPE_PRESETS with canonical TP53 + tier2_rna + purity fidelity', () => {
      expect(Object.keys(TERMINAL_U1_ARCHETYPE_PRESETS).sort()).toEqual(
        ARCHETYPE_IDS,
      );
      expect(TERMINAL_U1_ARCHETYPE_PRESETS['1a'].tier2_rna).toMatchObject({
        z_FOLR1: 2.1,
        z_TOP1: 1.4,
      });
      expect(TERMINAL_U1_ARCHETYPE_PRESETS['1a'].tier3_kinetics.kelim_k).toBe(0.87);
      expect(TERMINAL_U1_ARCHETYPE_PRESETS['1b'].tier1_dna.tumor_purity).toBe(0.75);
      expect(TERMINAL_U1_ARCHETYPE_PRESETS['3'].tier2_rna).toMatchObject({
        z_CCNE1: 2.4,
        z_E2F1: 1.8,
      });
      expect(TERMINAL_U1_ARCHETYPE_PRESETS['4'].tier2_rna).toMatchObject({
        z_CDH6: 2.2,
        z_TOP1: 1.3,
      });
      for (const id of ARCHETYPE_IDS) {
        const muts = TERMINAL_U1_ARCHETYPE_PRESETS[id].tier1_dna.mutations;
        expect(muts.some((m) => m.gene === 'TP53')).toBe(true);
      }
    });

    it.each(ARCHETYPE_IDS)(
      'archetype %s — structuredMuts keep zygosity/loh/vaf/consequence/copy_number/reversion/evo2 fields',
      (id) => {
        const preset = TERMINAL_U1_ARCHETYPE_PRESETS[id];
        const chart = {
          patient_id: `arch-${id}`,
          cancer_type: preset.cancer_type,
          stage: preset.stage,
          mutations: preset.tier1_dna.mutations,
          tumor_context: {
            tumor_purity: preset.tier1_dna.tumor_purity,
            seq_scores: { s3: 0.42 },
            s3_score: 0.42,
            ccne1_amp: preset.tier1_dna.ccne1_amp,
            ccne1_cn: preset.tier1_dna.ccne1_cn,
            mbd4_lof: preset.tier1_dna.mbd4_lof,
            cna: preset.tier1_dna.cna,
          },
          biomarkers: {},
        };
        const req = buildTherapyFitV4Request(chart, `arch-${id}`);
        expect(req.tier1_dna).toBeTruthy();
        expect(Array.isArray(req.tier1_dna.mutations)).toBe(true);
        expect(req.tier1_dna.mutations.length).toBeGreaterThan(0);

        // tier1 DNA scalar fields preserved when present on chart/tumor
        if (preset.tier1_dna.tumor_purity != null) {
          expect(req.tier1_dna.tumor_purity).toBe(preset.tier1_dna.tumor_purity);
        }
        expect(req.tier1_dna.seq_scores).toEqual({ s3: 0.42 });

        for (const src of preset.tier1_dna.mutations) {
          const found = req.tier1_dna.mutations.find(
            (m) =>
              m.gene === src.gene &&
              (src.hgvs_p ? m.hgvs_p === src.hgvs_p : true) &&
              (src.copy_number != null ? m.copy_number === src.copy_number : true),
          );
          expect(found, `missing mutation ${src.gene} ${src.hgvs_p || ''}`).toBeTruthy();
          for (const key of [
            'zygosity',
            'loh',
            'vaf',
            'consequence',
            'copy_number',
            'cna_type',
            'reversion',
            'is_reversion',
            'restores_reading_frame',
            'evo2_delta_nats',
            'sae_layer26_focal_peak',
            'delta_ll_rev_to_wt_nats',
            'classification',
            'clinical_significance',
          ]) {
            if (Object.prototype.hasOwnProperty.call(src, key)) {
              expect(found[key]).toEqual(src[key]);
            }
          }
        }
      },
    );

    it('does not fabricate defaults for absent v2 mutation fields', () => {
      const req = buildTherapyFitV4Request(
        {
          patient_id: 'PT-MIN',
          mutations: [{ gene: 'TP53', hgvs_p: 'p.R175H' }],
        },
        'PT-MIN',
      );
      const m = req.tier1_dna.mutations[0];
      expect(m.gene).toBe('TP53');
      expect(m).not.toHaveProperty('zygosity');
      expect(m).not.toHaveProperty('loh');
      expect(m).not.toHaveProperty('vaf');
      expect(m).not.toHaveProperty('restores_reading_frame');
    });
  });

  describe('formatReceiptEntries priority keys', () => {
    it('never drops h_plus_v2 / p_kill_v2 / contradiction_score_v2 / adc_3gate_operator behind a slice', () => {
      const receipts = {
        noise_floor: 0.01,
        unused_a: 1,
        unused_b: 2,
        unused_c: 3,
        unused_d: 4,
        unused_e: 5,
        h_plus_v2: 0.71,
        p_kill_v2: 0.66,
        contradiction_score_v2: 0.12,
        sl_dosage_weights: { MBD4: 1.0 },
        adc_3gate_operator: { gate1_mailbox_z: 0.4 },
      };
      const entries = formatReceiptEntries(receipts);
      const keys = entries.map((e) => e.key);
      expect(keys).toContain('h_plus_v2');
      expect(keys).toContain('p_kill_v2');
      expect(keys).toContain('contradiction_score_v2');
      expect(keys).toContain('sl_dosage_weights');
      expect(keys).toContain('adc_3gate_operator');
      // Priority keys appear before non-priority
      expect(keys.indexOf('h_plus_v2')).toBeLessThan(keys.indexOf('noise_floor'));
    });
  });

  describe('TherapyFitV4Section ReceiptStrip + receipts + archetypes', () => {
    it('renders v2 artifact locks, PARP gate, and priority statistical receipts', async () => {
      render(<TherapyFitV4Section patientId="PT-AK" />);

      await waitFor(() => {
        expect(screen.getAllByText('Ceralasertib').length).toBeGreaterThan(0);
      });

      expect(screen.getByTestId('therapy-fit-receipt-strip')).toBeTruthy();
      expect(screen.getAllByText(/189b112a546c70e0/).length).toBeGreaterThan(0);
      expect(screen.getAllByText(/413f2d67b53b9067/).length).toBeGreaterThan(0);
      expect(screen.getAllByText(/b0237d1651374eac/).length).toBeGreaterThan(0);
      expect(screen.getAllByText(/5eb8028a569f25ee/).length).toBeGreaterThan(0);
      expect(screen.getAllByText(/92788d355742cf5e/).length).toBeGreaterThan(0);

      expect(screen.getByTestId('parp-falsification-gate')).toBeTruthy();
      expect(screen.getAllByText(/EVO2_READING_FRAME_REVERSION_DETECTED/).length).toBeGreaterThan(0);

      expect(screen.getByTestId('receipt-h_plus_v2')).toBeTruthy();
      expect(screen.getByTestId('receipt-p_kill_v2')).toBeTruthy();
      expect(screen.getByTestId('receipt-contradiction_score_v2')).toBeTruthy();
      expect(screen.getByTestId('receipt-sl_dosage_weights')).toBeTruthy();
      expect(screen.getByTestId('receipt-adc_3gate_operator')).toBeTruthy();
      expect(screen.getByText(/gate1_mailbox_z/)).toBeTruthy();
    });

    it('exposes archetype selector for 1a–4', async () => {
      render(<TherapyFitV4Section patientId="PT-AK" />);
      await waitFor(() => {
        expect(screen.getByTestId('terminal-u1-archetype-selector')).toBeTruthy();
      });
      for (const id of ['1a', '1b', '2a', '2b', '3', '4']) {
        expect(screen.getByRole('button', { name: TERMINAL_U1_ARCHETYPE_PRESETS[id].label })).toBeTruthy();
      }
      fireEvent.click(screen.getByRole('button', { name: TERMINAL_U1_ARCHETYPE_PRESETS['4'].label }));
      await waitFor(() => {
        expect(patientApi.scoreTherapyFitV4).toHaveBeenCalled();
        const lastReq = patientApi.scoreTherapyFitV4.mock.calls.at(-1)[0];
        expect(lastReq.tier1_dna.mutations.some((m) => m.restores_reading_frame === true)).toBe(true);
      });
    });
  });

  describe('MatrixRegimenHazardPanel classified_alterations', () => {
    it('renders dosage_weight, zygosity_weight, and TERMINAL U1 verdicts', async () => {
      render(
        <MatrixRegimenHazardPanel
          patientId="PT-AK"
          v4Result={TERMINAL_U1_V4_RESPONSE}
        />,
      );
      await waitFor(() => {
        expect(screen.getByTestId('classified-alterations')).toBeTruthy();
      });
      expect(
        screen.getByTestId('alteration-verdict-CIS_READING_FRAME_REVERSION_RESTORES_ORF'),
      ).toBeTruthy();
      expect(
        screen.getByTestId('alteration-verdict-BENIGN_CTERM_POLYMORPHIC_TRUNCATION_EXCLUDED'),
      ).toBeTruthy();
      expect(screen.getByText('CIS_READING_FRAME_REVERSION_RESTORES_ORF')).toBeTruthy();
    });
  });

  describe('TumorBoardResistanceSlPanel v2_therapy_switch_hazards', () => {
    it('renders reversion_wee1_adavosertib and sibling switch hazards from v4Result', async () => {
      render(
        <TumorBoardResistanceSlPanel
          patientChart={{ patient_id: 'PT-AK', mutations: [] }}
          trialsPayload={null}
          v4Result={TERMINAL_U1_V4_RESPONSE}
        />,
      );
      await waitFor(() => {
        expect(screen.getByTestId('v2-therapy-switch-hazards')).toBeTruthy();
      });
      expect(screen.getByTestId('v2-hazard-reversion_wee1_adavosertib')).toBeTruthy();
      expect(screen.getByTestId('v2-hazard-reversion_atr_ceralasertib')).toBeTruthy();
      expect(screen.getByTestId('v2-hazard-ber_gem_carbo_combo')).toBeTruthy();
      expect(screen.getByText('reversion_wee1_adavosertib')).toBeTruthy();
    });
  });

  describe('Modular anti-monolith line-budget enforcement', () => {
    it('enforces strict modular file budgets across patientApi, terminalU1Archetypes, tumorBoardApi, and TherapyFitV4Section', async () => {
      const fs = await import('node:fs');
      const path = await import('node:path');
      const srcRoot = path.resolve(__dirname, '..');
      const budgets = [
        ['lib/terminalU1Archetypes.js', 320],
        ['lib/tumorBoardApi.js', 360],
        ['lib/patientApi.js', 960],
        ['components/therapy-fit/TherapyFitV4ReceiptStrip.jsx', 260],
        ['components/therapy-fit/TherapyFitV4Section.jsx', 300],
      ];
      for (const [relPath, maxLines] of budgets) {
        const full = path.join(srcRoot, relPath);
        expect(fs.existsSync(full), `missing modular file ${relPath}`).toBe(true);
        const lineCount = fs.readFileSync(full, 'utf8').split('\n').length;
        expect(lineCount, `${relPath} (${lineCount} lines) exceeds ${maxLines}`).toBeLessThanOrEqual(maxLines);
      }
    });
  });
});
