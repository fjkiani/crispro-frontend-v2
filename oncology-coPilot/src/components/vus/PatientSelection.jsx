import React, { useState } from 'react';

const PatientSelection = ({
    patientIds = [],
    onSelect,
    userEmail,
    isLoading = false
}) => {
    const [typedId, setTypedId] = useState('');
    const ids = Array.isArray(patientIds) ? patientIds : [];

    const submitTyped = () => {
        const pid = typedId.trim();
        if (!pid) return;
        onSelect(pid);
    };

    return (
        <div className="p-4 bg-gray-800 rounded-lg shadow-xl border border-gray-700 text-center py-10 max-w-2xl mx-auto mt-10">
            <h2 className="text-2xl font-bold text-gray-200 mb-4">Mutation Explorer</h2>
            <p className="text-xl text-gray-400 mb-8">
                Select or enter a real patient ID. Fake demo IDs are disabled.
            </p>

            <div className="max-w-xs mx-auto space-y-4">
                {ids.length > 0 ? (
                    <div>
                        <label htmlFor="patient-select" className="block text-sm font-medium text-gray-400 mb-2 text-left">
                            Select Patient ID
                        </label>
                        <select
                            id="patient-select"
                            className="w-full p-3 bg-gray-700 border border-gray-600 rounded-md text-white shadow-sm focus:ring-2 focus:ring-purple-500 focus:border-purple-500 outline-none appearance-none transition-all"
                            onChange={(e) => onSelect(e.target.value)}
                            defaultValue=""
                            disabled={isLoading}
                        >
                            <option value="" disabled>-- Choose Patient --</option>
                            {ids.map(pid => (
                                <option key={pid} value={pid}>{pid}</option>
                            ))}
                        </select>
                    </div>
                ) : (
                    <p className="text-sm text-amber-300/90 text-left">
                        MISSING_PATIENT_LIST: no backend patient IDs supplied. Enter an ID explicitly.
                    </p>
                )}

                <div>
                    <label htmlFor="patient-typed" className="block text-sm font-medium text-gray-400 mb-2 text-left">
                        Enter Patient ID
                    </label>
                    <div className="flex gap-2">
                        <input
                            id="patient-typed"
                            type="text"
                            value={typedId}
                            onChange={(e) => setTypedId(e.target.value)}
                            className="flex-1 p-3 bg-gray-700 border border-gray-600 rounded-md text-white"
                            placeholder="patient_id"
                            disabled={isLoading}
                        />
                        <button
                            type="button"
                            onClick={submitTyped}
                            disabled={isLoading || !typedId.trim()}
                            className="px-4 py-2 bg-purple-700 hover:bg-purple-600 disabled:opacity-40 rounded-md text-white font-semibold"
                        >
                            Open
                        </button>
                    </div>
                </div>
            </div>

            {userEmail && (
                <p className="mt-6 text-sm text-gray-400">
                    Signed in as <strong>{userEmail}</strong>. No email→patient hardcode mapping.
                </p>
            )}
        </div>
    );
};

export default PatientSelection;
