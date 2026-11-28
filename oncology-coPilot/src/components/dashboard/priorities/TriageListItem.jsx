import React from 'react';
import { Link } from 'react-router-dom';

const TriageListItem = ({ item }) => {
  const patientId = item.patient_id || item.patientId || item.id;
  const name = item.name || item.full_name || '—';
  const mrn = item.mrn || item.MRN || '—';
  const cancerType = item.cancer_type || item.disease || '—';
  const summary = item.summary || item.alert || '';
  const risk = item.risk || item.priority || '—';
  const doorHint = item.door_hint || item.active_door || null;
  const pgxCount = Number(item.pgx_alert_count) || 0;
  const mtbSigned = item.mtb_signed === true || Boolean(item.latest_mtb_decision);

  const riskColor = {
    Critical: 'bg-red-500',
    High: 'bg-orange-500',
    Medium: 'bg-yellow-500',
    Low: 'bg-green-600',
  };

  return (
    <div className="bg-gray-700 p-4 rounded-lg" data-testid="triage-list-item">
      <div className="flex justify-between items-center gap-2 flex-wrap">
        <div>
          <span className="font-bold text-lg">{patientId || '—'}</span>
          <div className="text-xs text-gray-300 mt-0.5">
            {name} · MRN {mrn} · {cancerType}
          </div>
        </div>
        <span className={`px-2 py-1 text-xs font-bold rounded-full ${riskColor[risk] || 'bg-gray-500'}`}>
          {risk}
        </span>
      </div>
      {summary && <p className="text-sm text-gray-300 mt-2">{summary}</p>}
      <div className="flex flex-wrap gap-2 mt-2">
        {doorHint && (
          <span className="text-xs px-2 py-0.5 rounded bg-indigo-900/60 border border-indigo-500/40">
            Door: {String(doorHint)}
          </span>
        )}
        {pgxCount > 0 && (
          <span className="text-xs px-2 py-0.5 rounded bg-amber-900/60 border border-amber-500/40">
            PGx alerts: {pgxCount}
          </span>
        )}
        <span className={`text-xs px-2 py-0.5 rounded border ${mtbSigned ? 'bg-emerald-900/50 border-emerald-500/40' : 'bg-gray-800 border-gray-600'}`}>
          MTB: {mtbSigned ? 'Signed' : 'Open'}
        </span>
      </div>
      <div className="flex justify-end gap-3 mt-3 text-sm">
        <Link
          to={`/hospital/tumor-board?patientId=${encodeURIComponent(patientId || '')}`}
          className="text-indigo-300 hover:underline"
        >
          Open Tumor Board →
        </Link>
        <Link
          to={`/medical-records/${encodeURIComponent(patientId || '')}`}
          className="text-sky-300 hover:underline"
        >
          EMR Chart →
        </Link>
      </div>
    </div>
  );
};

export default TriageListItem;
