/**
 * PatientKnowledgeBase - Full Knowledge Base Page
 *
 * Standalone page for patient knowledge base management.
 * Route: /patient/knowledge-base
 *
 * Research Use Only - Not for Clinical Decision Making
 */

import React from 'react';
import { useParams } from 'react-router-dom';
import PatientKBDashboard from '../components/patient/PatientKBDashboard';

export default function PatientKnowledgeBase() {
  const { patientId } = useParams();

  // Fail-closed: no Ayesha-as-default comfort swap.
  if (!patientId) {
    return (
      <div className="p-6 text-gray-200">
        <h1 className="text-xl font-semibold mb-2">Patient Knowledge Base</h1>
        <p className="text-sm text-red-300">
          MISSING_PATIENT_ID: open /patient/knowledge-base/:patientId. Defaulting to a demo profile is disabled.
        </p>
      </div>
    );
  }

  return (
    <PatientKBDashboard
      patientId={patientId}
      patientProfile={null}
    />
  );
}
