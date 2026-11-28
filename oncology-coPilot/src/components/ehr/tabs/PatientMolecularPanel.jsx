import React, { useMemo, useState } from 'react';
import { Link } from 'react-router-dom';
import {
    IconDna2, IconLayoutKanban, IconSearch, IconUsersGroup,
} from '@tabler/icons-react';
import {
    matchTrials,
    saveTrialToWorkflow,
    searchEvidence,
} from '../../../lib/patientApi';

export const UNMEASURED = 'UNMEASURED';

const isMissing = (v) => v === null || v === undefined || v === '';

function display(v) {
    if (isMissing(v)) return UNMEASURED;
    if (typeof v === 'object') return JSON.stringify(v);
    return String(v);
}

function pickFirst(...vals) {
    for (const v of vals) if (!isMissing(v)) return v;
    return null;
}

function Stat({ label, value, hint }) {
    const missing = isMissing(value);
    return (
        <div className={`p-3 rounded border ${missing ? 'bg-gray-50 border-dashed border-gray-300' : 'bg-white border-gray-200'}`}>
            <p className="text-xs uppercase tracking-wide text-gray-500">{label}</p>
            <p className={`text-lg font-semibold ${missing ? 'text-gray-400' : 'text-gray-900'}`}>{display(value)}</p>
            {missing && hint && <p className="text-[11px] text-gray-400">{hint}</p>}
        </div>
    );
}

function variantLabel(m) {
    const gene = pickFirst(m.gene, m.hugo_gene_symbol, m.symbol) || 'Unknown gene';
    const change = pickFirst(m.hgvs_p, m.protein_change, m.variant, m.name);
    const type = pickFirst(m.variant_type, m.classification, m.significance);
    return [gene, change, type ? `(${type})` : null].filter(Boolean).join(' ');
}

function trialScoreBits(trial) {
    const t = trial || {};
    return [
        ['match_score', t.match_score],
        ['base_dot', t.base_dot],
        ['orthogonal_subgate_dot', t.orthogonal_subgate_dot],
        ['sl_corroborated', t.sl_corroborated],
    ].filter(([, v]) => !isMissing(v));
}

export default function PatientMolecularPanel({ patientId, patientData }) {
    const [trials, setTrials] = useState(null);
    const [trialSource, setTrialSource] = useState(null);
    const [trialError, setTrialError] = useState(null);
    const [trialBusy, setTrialBusy] = useState(false);
    const [savedIds, setSavedIds] = useState({});

    const [evidenceQuery, setEvidenceQuery] = useState('');
    const [evidence, setEvidence] = useState(null);
    const [evidenceError, setEvidenceError] = useState(null);
    const [evidenceBusy, setEvidenceBusy] = useState(false);

    const tumor = patientData?.tumor_context || {};
    const biomarkers = patientData?.biomarkers || {};
    const somatic = useMemo(() => {
        const list = patientData?.mutations || tumor.somatic_mutations || [];
        return Array.isArray(list) ? list : [];
    }, [patientData, tumor]);
    const germline = useMemo(() => {
        const list = patientData?.germline_variants || patientData?.germline?.mutations || patientData?.germline || [];
        return Array.isArray(list) ? list : [];
    }, [patientData]);

    const hrd = pickFirst(biomarkers.hrd_score, tumor.hrd_score, tumor.hrd?.score);
    const tmb = pickFirst(biomarkers.tmb, tumor.tmb, tumor.tmb_score);
    const msi = pickFirst(biomarkers.msi_status, tumor.msi_status, biomarkers.msi);
    const kelim = pickFirst(biomarkers.kelim, tumor.kelim, patientData?.kelim);
    const pgx = pickFirst(biomarkers.pgx, patientData?.pgx, patientData?.pgx_status);
    const ca125 = pickFirst(
        biomarkers.ca125,
        patientData?.labs?.ca125_value,
        patientData?.ca125_value,
        tumor.ca125,
    );
    const ca125Trend = patientData?.ca125_history || patientData?.biomarkers?.ca125_history;

    const runTrialMatch = async () => {
        setTrialBusy(true);
        setTrialError(null);
        try {
            const result = await matchTrials({
                patientId,
                chart: patientData,
                query: patientData?.diagnosis?.primary || patientData?.cancer_type || patientData?.disease || '',
                topK: 10,
            });
            setTrials(result.trials);
            setTrialSource(result.source);
        } catch (e) {
            setTrialError(e.message);
            setTrials(null);
        } finally {
            setTrialBusy(false);
        }
    };

    const addToWorkflow = async (trial) => {
        const key = trial.nct_id || trial.nctId || trial.id;
        try {
            await saveTrialToWorkflow(
                { ...trial, nct_id: trial.nct_id || trial.nctId || trial.trial_id || key },
                { column: 'review_required' },
            );
            setSavedIds((s) => ({ ...s, [key]: true }));
        } catch (e) {
            setTrialError(`Add to workflow failed: ${e.message}`);
        }
    };

    const runEvidence = async (e) => {
        e.preventDefault();
        if (!evidenceQuery.trim()) return;
        setEvidenceBusy(true);
        setEvidenceError(null);
        try {
            const body = await searchEvidence(evidenceQuery.trim(), patientId);
            const list = Array.isArray(body) ? body : body?.results || body?.hits || body?.documents || [];
            setEvidence({ list, answer: body?.answer || body?.summary || null });
        } catch (err) {
            setEvidenceError(err.message);
            setEvidence(null);
        } finally {
            setEvidenceBusy(false);
        }
    };

    return (
        <section className="mb-6 p-4 bg-white rounded shadow space-y-5">
            <div className="flex flex-wrap items-center justify-between gap-2 border-b pb-2">
                <h3 className="text-xl font-semibold text-gray-800 flex items-center gap-2">
                    <IconDna2 size={22} /> Molecular Profile
                </h3>
                <Link
                    to={`/hospital/tumor-board/${encodeURIComponent(patientId || '')}`}
                    className="px-4 py-2 rounded-md text-sm font-semibold text-white bg-indigo-600 hover:bg-indigo-700"
                >
                    Launch Molecular Tumor Board
                </Link>
            </div>

            <div className="grid grid-cols-2 md:grid-cols-3 lg:grid-cols-6 gap-3">
                <Stat label="HRD" value={hrd} hint="Needs HRD assay" />
                <Stat label="TMB" value={tmb} hint="Needs CGP" />
                <Stat label="MSI" value={msi} />
                <Stat label="KELIM" value={kelim} hint="Needs serial CA-125" />
                <Stat label="PGx" value={pgx} />
                <Stat label="CA-125" value={ca125} />
            </div>
            {Array.isArray(ca125Trend) && ca125Trend.length > 0 && (
                <p className="text-xs text-gray-600">
                    CA-125 history: {ca125Trend.map((p) => `${display(p.value)}${p.date ? ` (${p.date})` : ''}`).join(' → ')}
                </p>
            )}

            <div className="grid md:grid-cols-2 gap-4">
                <div>
                    <h4 className="font-semibold text-gray-700 mb-1">Somatic mutations ({somatic.length})</h4>
                    {somatic.length === 0 ? (
                        <p className="text-sm text-gray-500">None recorded.</p>
                    ) : (
                        <div className="space-y-1">
                            {somatic.map((m, i) => (
                                <div key={m.mutation_id || `s-${i}`} className="p-2 border rounded bg-gray-50 text-sm">{variantLabel(m)}</div>
                            ))}
                        </div>
                    )}
                </div>
                <div>
                    <h4 className="font-semibold text-gray-700 mb-1">Germline variants ({germline.length})</h4>
                    {germline.length === 0 ? (
                        <p className="text-sm text-gray-500">None recorded.</p>
                    ) : (
                        <div className="space-y-1">
                            {germline.map((m, i) => (
                                <div key={m.variant_id || `g-${i}`} className="p-2 border rounded bg-gray-50 text-sm">{variantLabel(m)}</div>
                            ))}
                        </div>
                    )}
                </div>
            </div>

            <div className="border-t pt-4">
                <div className="flex items-center justify-between mb-2">
                    <h4 className="font-semibold text-gray-700 flex items-center gap-2"><IconUsersGroup size={18} /> Trial matching</h4>
                    <button
                        type="button"
                        onClick={runTrialMatch}
                        disabled={trialBusy || !patientId}
                        className="px-3 py-1.5 rounded-md text-xs font-semibold text-white bg-purple-600 hover:bg-purple-700 disabled:bg-gray-300"
                    >
                        {trialBusy ? 'Matching…' : 'Match trials'}
                    </button>
                </div>
                {trialError && <p className="text-sm text-red-600 mb-2">{trialError}</p>}
                {trials && trials.length === 0 && <p className="text-sm text-gray-500">No trials returned.</p>}
                {trialSource && trials?.length > 0 && (
                    <p className="text-[11px] text-gray-400 mb-1">source: {trialSource}</p>
                )}
                <ul className="space-y-2">
                    {(trials || []).map((trial, i) => {
                        const key = trial.nct_id || trial.nctId || trial.id || i;
                        const bits = trialScoreBits(trial);
                        return (
                            <li key={key} className="border border-gray-200 rounded p-3 text-sm">
                                <p className="font-semibold text-gray-800">{trial.title || trial.brief_title || key}</p>
                                <p className="text-xs text-gray-500">{trial.nct_id || trial.nctId || ''}{trial.phase ? ` · Phase ${trial.phase}` : ''}{trial.status ? ` · ${trial.status}` : ''}</p>
                                {bits.length > 0 && (
                                    <p className="text-xs text-gray-700 mt-1">
                                        {bits.map(([k, v]) => `${k}: ${typeof v === 'number' ? v.toFixed(3) : String(v)}`).join(' · ')}
                                    </p>
                                )}
                                <button
                                    type="button"
                                    onClick={() => addToWorkflow(trial)}
                                    disabled={savedIds[trial.nct_id || trial.nctId || trial.id]}
                                    className="mt-2 border border-indigo-300 text-indigo-700 bg-indigo-50 hover:bg-indigo-100 disabled:opacity-60 text-xs font-semibold py-1 px-3 rounded inline-flex items-center gap-1"
                                >
                                    <IconLayoutKanban size={14} /> {savedIds[trial.nct_id || trial.nctId || trial.id] ? 'Added to Workflow' : 'Add to Workflow'}
                                </button>
                            </li>
                        );
                    })}
                </ul>
            </div>

            <div className="border-t pt-4">
                <h4 className="font-semibold text-gray-700 mb-2 flex items-center gap-2"><IconSearch size={18} /> Evidence search</h4>
                <form onSubmit={runEvidence} className="flex gap-2">
                    <input
                        value={evidenceQuery}
                        onChange={(e) => setEvidenceQuery(e.target.value)}
                        placeholder="e.g. PARP inhibitor resistance reversion mutation"
                        className="flex-grow border rounded px-2 py-1 text-sm"
                    />
                    <button
                        type="submit"
                        disabled={evidenceBusy || !evidenceQuery.trim()}
                        className="px-3 py-1.5 rounded-md text-xs font-semibold text-white bg-teal-600 hover:bg-teal-700 disabled:bg-gray-300"
                    >
                        {evidenceBusy ? 'Searching…' : 'Search'}
                    </button>
                </form>
                {evidenceError && <p className="text-sm text-red-600 mt-2">{evidenceError}</p>}
                {evidence?.answer && <p className="text-sm text-gray-800 mt-2 whitespace-pre-wrap">{evidence.answer}</p>}
                {evidence && evidence.list.length === 0 && !evidence.answer && (
                    <p className="text-sm text-gray-500 mt-2">No evidence returned.</p>
                )}
                <ul className="mt-2 space-y-2">
                    {(evidence?.list || []).map((h, i) => (
                        <li key={h.id || h.pmid || i} className="text-sm border rounded p-2 bg-gray-50">
                            <p className="font-medium">{h.title || h.source || h.pmid || `Result ${i + 1}`}</p>
                            {(h.snippet || h.abstract || h.text) && (
                                <p className="text-xs text-gray-600 mt-1">{String(h.snippet || h.abstract || h.text).slice(0, 400)}</p>
                            )}
                            {(h.url || h.pmid) && (
                                <a
                                    className="text-xs text-indigo-600 underline"
                                    target="_blank"
                                    rel="noreferrer"
                                    href={h.url || `https://pubmed.ncbi.nlm.nih.gov/${h.pmid}/`}
                                >
                                    {h.url || `PMID ${h.pmid}`}
                                </a>
                            )}
                        </li>
                    ))}
                </ul>
            </div>
        </section>
    );
}
