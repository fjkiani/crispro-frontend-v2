import React, { useMemo } from 'react';
import { Link } from 'react-router-dom';

const OverviewColumn = ({ flowData = [], riskData = [], triageData = [], mutationData = [] }) => {
  const triage = Array.isArray(triageData) ? triageData : [];
  const criticalHigh = triage.filter((t) => {
    const r = String(t.risk || t.priority || t.alert || '').toLowerCase();
    return r.includes('critical') || r.includes('high');
  }).length;
  const pgxAlerts = triage.reduce((acc, t) => acc + (Number(t.pgx_alert_count) || 0), 0);
  const mtbSigned = triage.filter((t) => t.mtb_signed === true || t.latest_mtb_decision).length;
  const cohortSize = triage.length
    || (Array.isArray(flowData) ? flowData.reduce((a, x) => a + (Number(x.value) || 0), 0) : 0)
    || (Array.isArray(mutationData) ? mutationData.length : 0);

  const cards = useMemo(() => ([
    { label: 'EMR Cohort Size', value: cohortSize },
    { label: 'Critical/High Triage', value: criticalHigh },
    { label: 'Active PGx Alerts', value: pgxAlerts },
    { label: 'MTB Signed Decisions', value: mtbSigned },
  ]), [cohortSize, criticalHigh, pgxAlerts, mtbSigned]);

  return (
    <div className="space-y-6" data-testid="population-overview-column">
      <div className="bg-gray-800 p-6 rounded-lg shadow-lg">
        <h2 className="text-xl font-semibold mb-4">At-a-Glance</h2>
        <div className="grid grid-cols-1 gap-3">
          {cards.map((c) => (
            <div key={c.label} className="bg-gray-900/60 border border-gray-700 rounded-lg p-3">
              <div className="text-xs text-gray-400 uppercase tracking-wide">{c.label}</div>
              <div className="text-2xl font-bold mt-1">{c.value}</div>
            </div>
          ))}
        </div>
        <div className="mt-4 flex flex-col gap-2 text-sm">
          <Link to="/hospital/tumor-board" className="text-indigo-400 hover:underline">
            Open Molecular Tumor Board →
          </Link>
          <Link to="/medical-records" className="text-sky-400 hover:underline">
            Open EMR Patient Roster →
          </Link>
        </div>
        {Array.isArray(riskData) && riskData.length > 0 && (
          <p className="text-xs text-gray-500 mt-3">
            Risk bins: {riskData.map((r) => `${r.name || r.label}: ${r.value}`).join(' · ')}
          </p>
        )}
      </div>
    </div>
  );
};

export default OverviewColumn;
