/**
 * ResistanceProphetPanel — component tests driven by AK's REAL captured engine
 * output (ak_resistance_fixture.json), not a hand-written mock.
 *
 * The fixture is produced by running ResistanceProphetService against AK's real
 * profile (germline MBD4 p.K431Nfs*54 homozygous + PDGFRA VUS + somatic TP53)
 * with a real KELIM timing_context (k=0.0136, Unfavorable). Every asserted value
 * is a measured engine output.
 *
 * Anchors verified here:
 *   - probability gauge renders measured probability (0.892 -> 89%)
 *   - risk_level MEDIUM chip
 *   - ctDNA NOT_WIRED -> honest "not wired" disclosure (base fixture)
 *   - ctDNA HIGH -> SIMULATION_ANCHORED warning + +0.10 delta (ctdna_high fixture)
 *   - KELIM convergence DETECTED, k=0.0136, PENDING_REAL_DATA disclosure
 *   - MBD4 surfaced as SENSITIVITY marker with provenance badge
 *   - empty state renders honestly when no prediction is supplied
 */
import React from 'react';
import { render, screen } from '@testing-library/react';
import { describe, test, expect } from 'vitest';
import ResistanceProphetPanel, {
    CtDnaPriorIndicator,
    KelimConvergenceStatus,
    GenomicDriverBlock,
    ProphetProbabilityGauge,
} from './ResistanceProphetPanel';
import akFixture from './__tests__/fixtures/ak_resistance_fixture.json';

const basePrediction = akFixture.resistance_prediction;
const highCtdnaPrediction = akFixture.resistance_prediction_ctdna_high;
const genomicSignal = akFixture.genomic_signal;
const kelimConvergence = akFixture.kelim_convergence;

describe('ResistanceProphetPanel — AK real engine output', () => {
    test('renders measured probability gauge (0.892 -> 89%) and MEDIUM risk chip', () => {
        render(
            <ResistanceProphetPanel
                resistance_prediction={basePrediction}
                genomic_signal={genomicSignal}
                kelim_convergence={kelimConvergence}
            />
        );
        const gauge = screen.getByTestId('prophet-probability-gauge');
        expect(gauge).toBeInTheDocument();
        // measured probability 0.8920122166409545 -> 89%
        expect(screen.getByText('89%')).toBeInTheDocument();
        expect(screen.getByText('Moderate Risk')).toBeInTheDocument();
    });

    test('bakes in RUO + uncertainty disclosure', () => {
        render(<ResistanceProphetPanel resistance_prediction={basePrediction} />);
        expect(screen.getByTestId('ruo-badge')).toBeInTheDocument();
        const disclosure = screen.getByTestId('ruo-disclosure');
        expect(disclosure).toHaveTextContent('Research Use Only');
        expect(disclosure).toHaveTextContent('prognostic-only');
    });

    test('ctDNA NOT_WIRED renders honest not-wired disclosure (base fixture)', () => {
        render(<ResistanceProphetPanel resistance_prediction={basePrediction} />);
        const el = screen.getByTestId('ctdna-not-wired');
        expect(el).toBeInTheDocument();
        expect(el).toHaveTextContent('ctDNA prior not wired');
    });

    test('ctDNA HIGH renders SIMULATION_ANCHORED warning with +0.10 delta', () => {
        render(<ResistanceProphetPanel resistance_prediction={highCtdnaPrediction} />);
        const el = screen.getByTestId('ctdna-wired');
        expect(el).toBeInTheDocument();
        expect(el).toHaveTextContent('SIMULATION-ANCHORED');
        expect(el).toHaveTextContent('+0.10');
        expect(el).toHaveTextContent('never changes drug routing');
        // HIGH tier chip
        expect(screen.getByText('HIGH')).toBeInTheDocument();
    });

    test('KELIM convergence shows DETECTED, k=0.0136, and PENDING_REAL_DATA', () => {
        render(
            <ResistanceProphetPanel
                resistance_prediction={basePrediction}
                kelim_convergence={kelimConvergence}
            />
        );
        const el = screen.getByTestId('kelim-convergence-status');
        expect(el).toBeInTheDocument();
        expect(el).toHaveTextContent('CONVERGENCE DETECTED');
        expect(screen.getByTestId('kelim-k-value')).toHaveTextContent('0.0136');
        expect(screen.getByTestId('kelim-pending-real-data')).toHaveTextContent('PENDING_REAL_DATA');
    });

    test('MBD4 surfaced as SENSITIVITY marker with provenance badge', () => {
        render(
            <ResistanceProphetPanel
                resistance_prediction={basePrediction}
                genomic_signal={genomicSignal}
            />
        );
        const block = screen.getByTestId('genomic-driver-block');
        expect(block).toBeInTheDocument();
        expect(screen.getByTestId('sensitivity-MBD4')).toHaveTextContent('sensitivity marker');
        // provenance badge carries the alteration provenance label
        expect(screen.getByTestId('provenance-badge-MBD4')).toHaveTextContent('SOMATIC_MUTATION');
    });

    test('renders evaluated signal rows from the prediction', () => {
        render(<ResistanceProphetPanel resistance_prediction={basePrediction} />);
        // CA125_KINETICS is detected in the AK fixture and appears as a row
        const rows = screen.getAllByTestId('prophet-signal-row');
        expect(rows.length).toBeGreaterThan(0);
    });

    test('empty state renders honestly when no prediction supplied', () => {
        render(<ResistanceProphetPanel resistance_prediction={null} />);
        const el = screen.getByTestId('prophet-empty-state');
        expect(el).toBeInTheDocument();
        expect(el).toHaveTextContent('No resistance prediction is available');
        expect(el).toHaveTextContent('does not fabricate');
    });
});

describe('ResistanceProphetPanel — sub-component isolation', () => {
    test('CtDnaPriorIndicator returns null without ctdna_status', () => {
        const { container } = render(<CtDnaPriorIndicator provenance={{}} />);
        expect(container).toBeEmptyDOMElement();
    });

    test('ProphetProbabilityGauge clamps display to measured value', () => {
        render(<ProphetProbabilityGauge probability={0.1} riskLevel="LOW" confidence={0.6} />);
        expect(screen.getByText('10%')).toBeInTheDocument();
        expect(screen.getByText('Low Risk')).toBeInTheDocument();
    });

    test('KelimConvergenceStatus returns null without signal', () => {
        const { container } = render(<KelimConvergenceStatus signal={null} />);
        expect(container).toBeEmptyDOMElement();
    });

    test('GenomicDriverBlock returns null when no genes present', () => {
        const { container } = render(
            <GenomicDriverBlock genomicSignal={{ signal_type: 'GENE_LEVEL_RESISTANCE', detected: false, probability: 0, provenance: {} }} />
        );
        expect(container).toBeEmptyDOMElement();
    });
});


test('renders research shadow separately without presenting AUROC as confidence', () => {
    const prediction = {
        risk_level: 'LOW', probability: 0.3, confidence: 0.7, signals_detected: [], provenance: {},
        research_shadow: {
            status: 'EVALUATED_SHADOW_RUO', influences_routing: false,
            models: {
                track_b_v3: {
                    status: 'NOT_EVALUABLE_ARTIFACT_INCOMPLETE',
                    evidence_grade: 'DISCRIMINATION_VALIDATED_RUO__CALIBRATION_FAILED',
                    calibration_status: 'FAILED'
                },
                s3_resistance_oriented: {
                    status: 'EVALUATED_SHADOW_RUO',
                    research_stratum: 'S3_LOW__PLATINUM_RESISTANT_LEANING',
                    influences_routing: false
                }
            }
        }
    };
    render(<ResistanceProphetPanel resistance_prediction={prediction} />);
    expect(screen.getByTestId('research-shadow-status')).toHaveTextContent('no routing influence');
    expect(screen.getByTestId('track-b-shadow-status')).toHaveTextContent('calibration FAILED');
    expect(screen.getByTestId('s3-shadow-status')).toHaveTextContent('research stratification only');
    expect(screen.getByTestId('research-shadow-status')).not.toHaveTextContent('88% confidence');
});
