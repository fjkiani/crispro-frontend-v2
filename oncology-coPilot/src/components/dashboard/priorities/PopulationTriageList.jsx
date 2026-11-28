import React from 'react';
import TriageListItem from './TriageListItem';

const PopulationTriageList = ({ data }) => {
  const rows = Array.isArray(data) ? data : [];

  return (
    <div className="bg-gray-800 p-6 rounded-lg shadow-lg" data-testid="population-triage-list">
      <h2 className="text-xl font-semibold mb-4">Strategic Priorities</h2>
      {rows.length === 0 ? (
        <p className="text-sm text-gray-400">No triage patients in the live EMR cohort.</p>
      ) : (
        <div className="space-y-4">
          {rows.map((item) => (
            <TriageListItem
              key={item.patient_id || item.patientId || item.mrn || item.name}
              item={item}
            />
          ))}
        </div>
      )}
    </div>
  );
};

export default PopulationTriageList;
