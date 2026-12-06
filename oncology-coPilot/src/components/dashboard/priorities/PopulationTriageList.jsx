import React from 'react';
import TriageListItem from './TriageListItem';

/**
 * Fail-closed: no mock triage defaults. Empty list until real cohort data is passed.
 */
const PopulationTriageList = ({ data = [] }) => {
    if (!Array.isArray(data) || data.length === 0) {
        return (
            <div className="bg-gray-800 p-6 rounded-lg shadow-lg">
                <h2 className="text-xl font-semibold mb-4">Strategic Priorities</h2>
                <p className="text-sm text-gray-400">
                    No triage data. Pass a real cohort list via props — mock patients were removed.
                </p>
            </div>
        );
    }

    return (
        <div className="bg-gray-800 p-6 rounded-lg shadow-lg">
            <h2 className="text-xl font-semibold mb-4">Strategic Priorities</h2>
            <div className="space-y-4">
                {data.map(item => (
                    <TriageListItem key={item.patientId} item={item} />
                ))}
            </div>
        </div>
    );
};

export default PopulationTriageList;
