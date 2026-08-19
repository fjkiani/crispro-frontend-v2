/**
 * ResistanceProphetPanel — production-grade Resistance Prophet surface.
 *
 * Renders the v2 Resistance Prophet engine output (`resistance_prediction`
 * from the orchestrator) with:
 *   - a probability gauge (measured engine probability, 0-1)
 *   - a per-signal detection list with provenance badges
 *   - a ctDNA prior indicator (honest SIMULATION_ANCHORED / NOT_WIRED disclosure)
 *   - a KELIM × genotype convergence status block (PENDING_REAL_DATA disclosure)
 *   - a genomic sensitivity / resistance driver block (e.g. MBD4, CCNE1) with
 *     alteration-provenance badges (SOMATIC_MUTATION / CNA_AMPLIFICATION)
 *
 * RUO + uncertainty disclosure is baked in. Every number rendered is a measured
 * engine output carried through on the prediction object — nothing is fabricated.
 *
 * Empty / not-wired states are rendered honestly (no fake green).
 */
import React from 'react';
import {
    Paper,
    Box,
    Typography,
    Chip,
    LinearProgress,
    Alert,
    Divider,
    Tooltip,
    Grid,
} from '@mui/material';
import WarningAmberIcon from '@mui/icons-material/WarningAmber';
import ScienceIcon from '@mui/icons-material/Science';
import BiotechIcon from '@mui/icons-material/Biotech';
import TimelineIcon from '@mui/icons-material/Timeline';
import WaterDropIcon from '@mui/icons-material/WaterDrop';
import ShieldIcon from '@mui/icons-material/Shield';
import InfoOutlinedIcon from '@mui/icons-material/InfoOutlined';

// ---------------------------------------------------------------------------
// Display maps
// ---------------------------------------------------------------------------
const RISK_DISPLAY = {
    HIGH: { label: 'High Risk', color: 'error' },
    MEDIUM: { label: 'Moderate Risk', color: 'warning' },
    LOW: { label: 'Low Risk', color: 'success' },
    NOT_APPLICABLE: { label: 'Pre-Treatment / N/A', color: 'default' },
};

const SIGNAL_LABELS = {
    DNA_REPAIR_RESTORATION: 'DNA Repair Restoration',
    PATHWAY_ESCAPE: 'Pathway Escape',
    CA125_KINETICS: 'CA-125 Kinetics (KELIM)',
    KELIM_GENOTYPE_CONVERGENCE: 'KELIM × Genotype Convergence',
    GENE_LEVEL_RESISTANCE: 'Genomic Driver',
    TRANSCRIPTOMIC_RESISTANCE: 'Transcriptomic Resistance',
    DRUG_CLASS_RESISTANCE: 'Drug-Class Resistance',
    MRD_CTDNA: 'MRD / ctDNA',
    // legacy concatenated
    DNAREPAIRRESTORATION: 'DNA Repair Restoration',
    PATHWAYESCAPE: 'Pathway Escape',
    CA125KINETICS: 'CA-125 Kinetics (KELIM)',
};

const PROVENANCE_BADGE_COLOR = {
    CNA_AMPLIFICATION: 'secondary',
    SOMATIC_MUTATION: 'primary',
    'SOMATIC_MUTATION+CNA_AMPLIFICATION': 'error',
    GERMLINE: 'info',
};

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------
function normalizeSignal(raw) {
    if (!raw) return null;
    return {
        signal_type: raw.signal_type || raw.signaltype || null,
        detected: raw.detected ?? false,
        probability: raw.probability ?? 0,
        confidence: raw.confidence ?? 0,
        rationale: raw.rationale || '',
        provenance: raw.provenance || {},
    };
}

function signalLabel(type) {
    if (!type) return 'Unknown Signal';
    return SIGNAL_LABELS[type] || String(type).replace(/_/g, ' ');
}

function signalIcon(type, detected) {
    const color = detected ? 'error' : 'action';
    switch (type) {
        case 'CA125_KINETICS':
        case 'KELIM_GENOTYPE_CONVERGENCE':
        case 'CA125KINETICS':
            return <TimelineIcon color={color} fontSize="small" />;
        case 'GENE_LEVEL_RESISTANCE':
        case 'TRANSCRIPTOMIC_RESISTANCE':
            return <BiotechIcon color={color} fontSize="small" />;
        case 'MRD_CTDNA':
            return <WaterDropIcon color={color} fontSize="small" />;
        default:
            return <ScienceIcon color={color} fontSize="small" />;
    }
}

const pct = (v) => `${Math.round((v ?? 0) * 100)}%`;

// ---------------------------------------------------------------------------
// Sub-components
// ---------------------------------------------------------------------------

/** Probability gauge — measured engine probability with risk-level chip. */
export const ProphetProbabilityGauge = ({ probability, riskLevel, confidence }) => {
    const risk = RISK_DISPLAY[riskLevel] || RISK_DISPLAY.NOT_APPLICABLE;
    const value = Math.round((probability ?? 0) * 100);
    return (
        <Box data-testid="prophet-probability-gauge" sx={{ mb: 2 }}>
            <Box sx={{ display: 'flex', alignItems: 'baseline', justifyContent: 'space-between', mb: 0.5 }}>
                <Typography variant="h3" fontWeight={800} color={`${risk.color}.main`}>
                    {value}%
                </Typography>
                <Chip label={risk.label} color={risk.color} size="small" sx={{ fontWeight: 'bold' }} />
            </Box>
            <LinearProgress
                variant="determinate"
                value={value}
                color={risk.color === 'default' ? 'inherit' : risk.color}
                sx={{ height: 10, borderRadius: 5 }}
                aria-label="resistance probability"
            />
            <Box sx={{ display: 'flex', justifyContent: 'space-between', mt: 0.5 }}>
                <Typography variant="caption" color="text.secondary">
                    Resistance probability (measured engine output)
                </Typography>
                {confidence != null && (
                    <Typography variant="caption" color="text.secondary">
                        Confidence {pct(confidence)}
                    </Typography>
                )}
            </Box>
        </Box>
    );
};

/** ctDNA prior indicator — honest SIMULATION_ANCHORED / NOT_WIRED disclosure. */
export const ResearchShadowStatus = ({ shadow }) => {
    if (!shadow) return null;
    const models = shadow.models || {};
    const trackB = models.track_b_v3;
    const s3 = models.s3_resistance_oriented;
    return (
        <Alert severity="info" sx={{ mb: 2 }} data-testid="research-shadow-status">
            <Typography variant="subtitle2" fontWeight="bold">Research shadow — no routing influence</Typography>
            <Typography variant="caption" display="block">
                Status: {shadow.status || 'NOT_AVAILABLE'} · influences_routing=false
            </Typography>
            {trackB && (
                <Typography variant="caption" display="block" data-testid="track-b-shadow-status">
                    Track B v3: {trackB.status} · evidence {trackB.evidence_grade || 'NOT_ESTABLISHED'} · calibration {trackB.calibration_status || 'NOT_ESTABLISHED'}
                </Typography>
            )}
            {s3 && (
                <Typography variant="caption" display="block" data-testid="s3-shadow-status">
                    S3: {s3.status}{s3.research_stratum ? ` · ${s3.research_stratum}` : ''} · research stratification only
                </Typography>
            )}
            <Typography variant="caption" display="block">
                Model outputs are shown separately from the legacy score. AUROC is not patient confidence; zero observed events is not zero risk.
            </Typography>
        </Alert>
    );
};

export const CtDnaPriorIndicator = ({ provenance }) => {
    const status = provenance?.ctdna_status;
    if (!status) return null;

    if (status === 'NOT_WIRED_INTO_PROPHET') {
        return (
            <Alert severity="info" icon={<WaterDropIcon />} sx={{ mb: 2 }} data-testid="ctdna-not-wired">
                <strong>ctDNA prior not wired.</strong> No <code>ctdna_tier</code> (LOW/HIGH) was supplied to
                the Prophet, so no ctDNA/MRD prior was applied to the resistance probability.
            </Alert>
        );
    }

    // WIRED_SIMULATION_ANCHORED_PRIOR (or any wired variant)
    const delta = provenance?.ctdna_prior_delta;
    const tier = provenance?.ctdna_tier;
    return (
        <Alert severity="warning" icon={<WaterDropIcon />} sx={{ mb: 2 }} data-testid="ctdna-wired">
            <strong>ctDNA prior applied — SIMULATION-ANCHORED, prognostic-only.</strong>
            {tier != null && <> Tier <Chip label={String(tier)} size="small" color="warning" sx={{ mx: 0.5 }} /></>}
            {delta != null && <> contributed <strong>+{Number(delta).toFixed(2)}</strong> probability (bounded, capped at +0.10). </>}
            Anchored to a reproduced HGSOC cohort; <em>not</em> calibrated on CrisPRO outcome data and
            <strong> never changes drug routing</strong>.
        </Alert>
    );
};

/** KELIM × genotype convergence status — PENDING_REAL_DATA disclosure. */
export const KelimConvergenceStatus = ({ signal }) => {
    const s = normalizeSignal(signal);
    if (!s) return null;
    const prov = s.provenance || {};
    const k = prov.kelim_k;
    const calibration = prov.calibration_status;
    return (
        <Box data-testid="kelim-convergence-status" sx={{ mb: 2, p: 1.5, border: '1px solid', borderColor: 'divider', borderRadius: 1 }}>
            <Box sx={{ display: 'flex', alignItems: 'center', gap: 1, mb: 0.5 }}>
                <TimelineIcon color={s.detected ? 'error' : 'action'} fontSize="small" />
                <Typography variant="subtitle2" fontWeight="bold">
                    KELIM × Genotype Convergence
                </Typography>
                <Chip
                    label={s.detected ? 'CONVERGENCE DETECTED' : 'NO CONVERGENCE'}
                    color={s.detected ? 'error' : 'default'}
                    size="small"
                    variant={s.detected ? 'filled' : 'outlined'}
                />
            </Box>
            <Grid container spacing={2}>
                {k != null && (
                    <Grid item>
                        <Typography variant="caption" color="text.secondary">KELIM k</Typography>
                        <Typography variant="body2" fontWeight="bold" data-testid="kelim-k-value">{k}</Typography>
                    </Grid>
                )}
                <Grid item>
                    <Typography variant="caption" color="text.secondary">Probability</Typography>
                    <Typography variant="body2" fontWeight="bold">{pct(s.probability)}</Typography>
                </Grid>
                {prov.genotype_label && (
                    <Grid item>
                        <Typography variant="caption" color="text.secondary">Genotype</Typography>
                        <Typography variant="body2" fontWeight="bold">{prov.genotype_label}</Typography>
                    </Grid>
                )}
            </Grid>
            {calibration === 'PENDING_REAL_DATA' && (
                <Typography variant="caption" color="warning.main" sx={{ display: 'block', mt: 0.5 }} data-testid="kelim-pending-real-data">
                    Coefficients simulation-derived (Colomban 2023 anchored) — calibration PENDING_REAL_DATA.
                </Typography>
            )}
        </Box>
    );
};

/** A single detected / evaluated signal row with provenance badge. */
export const ProphetSignalRow = ({ signal }) => {
    const s = normalizeSignal(signal);
    if (!s) return null;
    const prov = s.provenance || {};
    const genes = [
        ...(prov.resistance_genes || []),
        ...(prov.sensitivity_genes || []),
    ];
    return (
        <Box data-testid="prophet-signal-row" sx={{ mb: 1.5, p: 1.5, bgcolor: 'background.paper', border: '1px solid', borderColor: 'divider', borderRadius: 1 }}>
            <Box sx={{ display: 'flex', alignItems: 'center', justifyContent: 'space-between', mb: 0.5 }}>
                <Box sx={{ display: 'flex', alignItems: 'center', gap: 1 }}>
                    {signalIcon(s.signal_type, s.detected)}
                    <Typography variant="subtitle2" fontWeight="bold">
                        {signalLabel(s.signal_type)}
                    </Typography>
                </Box>
                <Chip
                    label={s.detected ? 'DETECTED' : 'NOT DETECTED'}
                    color={s.detected ? 'error' : 'success'}
                    size="small"
                    variant={s.detected ? 'filled' : 'outlined'}
                />
            </Box>
            <Box sx={{ display: 'flex', alignItems: 'center', gap: 1, mb: genes.length ? 0.5 : 0 }}>
                <LinearProgress
                    variant="determinate"
                    value={(s.probability ?? 0) * 100}
                    color={s.detected ? 'error' : 'success'}
                    sx={{ flex: 1, height: 6, borderRadius: 1 }}
                />
                <Typography variant="caption" fontWeight="bold">{pct(s.probability)}</Typography>
            </Box>
            {genes.length > 0 && (
                <Box sx={{ display: 'flex', flexWrap: 'wrap', gap: 0.5, mt: 0.5 }}>
                    {genes.map((g, i) => (
                        <Tooltip key={i} title={g.mechanism || g.rationale || g.effect || ''} arrow>
                            <Chip
                                size="small"
                                icon={<BiotechIcon />}
                                label={`${g.gene}${g.effect ? ` · ${g.effect}` : ''}`}
                                color={PROVENANCE_BADGE_COLOR[g.alteration_provenance] || 'default'}
                                variant="outlined"
                                data-testid={`provenance-badge-${g.gene}`}
                            />
                        </Tooltip>
                    ))}
                </Box>
            )}
        </Box>
    );
};

/** Genomic sensitivity / resistance driver block (e.g. MBD4, CCNE1). */
export const GenomicDriverBlock = ({ genomicSignal }) => {
    const s = normalizeSignal(genomicSignal);
    if (!s) return null;
    const prov = s.provenance || {};
    const sensitivity = prov.sensitivity_genes || [];
    const resistance = prov.resistance_genes || [];
    if (!sensitivity.length && !resistance.length) return null;
    return (
        <Box data-testid="genomic-driver-block" sx={{ mb: 2 }}>
            <Typography variant="subtitle2" fontWeight="bold" sx={{ display: 'flex', alignItems: 'center', gap: 0.5, mb: 0.5 }}>
                <ShieldIcon fontSize="small" /> Genomic Drivers &amp; Sensitivity Markers
            </Typography>
            {resistance.map((g, i) => (
                <Alert key={`r-${i}`} severity="error" sx={{ mb: 0.5 }} icon={<BiotechIcon />}>
                    <strong>{g.gene}</strong> — resistance driver
                    {g.alteration_provenance && (
                        <Chip size="small" sx={{ ml: 1 }} label={g.alteration_provenance}
                              color={PROVENANCE_BADGE_COLOR[g.alteration_provenance] || 'default'} />
                    )}
                    {g.mechanism && <Typography variant="caption" display="block">{g.mechanism}</Typography>}
                </Alert>
            ))}
            {sensitivity.map((g, i) => (
                <Alert key={`s-${i}`} severity="success" sx={{ mb: 0.5 }} icon={<BiotechIcon />} data-testid={`sensitivity-${g.gene}`}>
                    <strong>{g.gene}</strong> — sensitivity marker (favorable prognosis)
                    {g.alteration_provenance && (
                        <Chip size="small" sx={{ ml: 1 }} label={g.alteration_provenance}
                              color={PROVENANCE_BADGE_COLOR[g.alteration_provenance] || 'default'}
                              data-testid={`provenance-badge-${g.gene}`} />
                    )}
                    {g.mechanism && <Typography variant="caption" display="block">{g.mechanism}</Typography>}
                </Alert>
            ))}
        </Box>
    );
};

// ---------------------------------------------------------------------------
// Main panel
// ---------------------------------------------------------------------------
const ResistanceProphetPanel = ({ resistance_prediction, genomic_signal, kelim_convergence, patient_profile }) => {
    // Honest empty state — no prediction object at all.
    if (!resistance_prediction) {
        return (
            <Paper sx={{ p: 3, mb: 3 }} data-testid="prophet-empty-state">
                <Box sx={{ display: 'flex', alignItems: 'center', gap: 1, mb: 1 }}>
                    <WarningAmberIcon color="action" />
                    <Typography variant="h6">Resistance Prophet</Typography>
                </Box>
                <Alert severity="info">
                    No resistance prediction is available for this patient yet. The Prophet evaluates once
                    treatment context and biomarker inputs are present — it does not fabricate a risk score
                    from empty inputs.
                </Alert>
            </Paper>
        );
    }

    const risk_level = resistance_prediction.risk_level || resistance_prediction.risklevel || 'NOT_APPLICABLE';
    const probability = resistance_prediction.probability ?? 0;
    const confidence = resistance_prediction.confidence ?? resistance_prediction.integrated_confidence ?? null;
    const provenance = resistance_prediction.provenance || {};
    const researchShadow = resistance_prediction.research_shadow || null;
    const signals = (resistance_prediction.signals_detected || resistance_prediction.signalsdetected || [])
        .map(normalizeSignal)
        .filter(Boolean);

    // Derive sub-blocks: prefer explicit props, else pull from the signal list.
    const kelimSignal = kelim_convergence
        || signals.find((s) => s.signal_type === 'KELIM_GENOTYPE_CONVERGENCE')
        || null;
    const genomicSignal = genomic_signal
        || signals.find((s) => s.signal_type === 'GENE_LEVEL_RESISTANCE')
        || null;
    const otherSignals = signals.filter(
        (s) => s !== kelimSignal && s.signal_type !== 'GENE_LEVEL_RESISTANCE'
    );

    return (
        <Paper sx={{ p: 3, mb: 3, borderLeft: '6px solid', borderColor: 'warning.main' }} data-testid="resistance-prophet-panel">
            {/* Header + RUO disclosure */}
            <Box sx={{ display: 'flex', alignItems: 'center', justifyContent: 'space-between', mb: 1 }}>
                <Box sx={{ display: 'flex', alignItems: 'center', gap: 1 }}>
                    <WarningAmberIcon color="warning" />
                    <Typography variant="h6">Resistance Prophet</Typography>
                    <Typography variant="caption" color="text.secondary">(3–6 month early warning)</Typography>
                </Box>
                <Tooltip title="Research-Use-Only. Supports, not replaces, clinical judgment." arrow>
                    <Chip icon={<InfoOutlinedIcon />} label="RUO" size="small" color="warning" variant="outlined" data-testid="ruo-badge" />
                </Tooltip>
            </Box>

            <Alert severity="info" sx={{ mb: 2 }} data-testid="ruo-disclosure">
                <strong>Research Use Only.</strong> This is a measured engine projection with simulation-anchored
                components (ctDNA prior, KELIM coefficients) that are <em>prognostic-only</em> and pending
                real-data calibration. It supports, not replaces, oncologist judgment.
            </Alert>

            <ResearchShadowStatus shadow={researchShadow} />

            {/* Probability gauge */}
            <ProphetProbabilityGauge probability={probability} riskLevel={risk_level} confidence={confidence} />

            <Divider sx={{ my: 2 }} />

            {/* ctDNA prior indicator */}
            <CtDnaPriorIndicator provenance={provenance} />

            {/* KELIM convergence */}
            {kelimSignal && <KelimConvergenceStatus signal={kelimSignal} />}

            {/* Genomic drivers / sensitivity */}
            {genomicSignal && <GenomicDriverBlock genomicSignal={genomicSignal} />}

            {/* Remaining signals */}
            {otherSignals.length > 0 && (
                <Box sx={{ mt: 1 }}>
                    <Typography variant="subtitle2" fontWeight="bold" sx={{ mb: 1 }}>
                        Evaluated Signals
                    </Typography>
                    {otherSignals.map((s, i) => (
                        <ProphetSignalRow key={i} signal={s} />
                    ))}
                </Box>
            )}

            {signals.length === 0 && !kelimSignal && !genomicSignal && (
                <Alert severity="info" sx={{ mt: 1 }} data-testid="no-signals-honest">
                    No resistance signals are currently active. This patient is pre-treatment or no signal
                    has fired — shown honestly rather than as a fabricated green.
                </Alert>
            )}
        </Paper>
    );
};

export default ResistanceProphetPanel;
