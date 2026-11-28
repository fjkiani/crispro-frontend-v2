import React, { useCallback, useEffect, useMemo, useState } from 'react';
import { Link, useNavigate, useParams } from 'react-router-dom';
import AgentInsightWidget from '../../components/AgentInsightWidget';
import TutorialTrigger from '../../components/TutorialSystem/TutorialTrigger';
import InteractiveGuide from '../../components/TutorialSystem/InteractiveGuide';
import PatientRecordViewer from '../../components/ehr/PatientRecordViewer';
import ChartQuickIntake from '../../components/ehr/ChartQuickIntake';
import RecordDetailsHeader from './components/record-details-header';
import { fetchPatientChart } from '../../lib/patientApi';

/**
 * EMR chart. All data comes from the backend (`GET /api/patients/:id`); no browser-side LLM calls.
 */
const SingleRecordDetails = () => {
  const { id: patientIdFromUrl } = useParams();
  const navigate = useNavigate();

  const [patientData, setPatientData] = useState(null);
  const [isLoadingEhr, setIsLoadingEhr] = useState(true);
  const [ehrError, setEhrError] = useState(null);
  const [showWorkflowGuide, setShowWorkflowGuide] = useState(false);

  const loadChart = useCallback(async () => {
    if (!patientIdFromUrl) {
      setEhrError('No patient ID specified in the URL.');
      setIsLoadingEhr(false);
      setPatientData(null);
      return;
    }
    setIsLoadingEhr(true);
    setEhrError(null);
    try {
      const chart = await fetchPatientChart(patientIdFromUrl);
      const diagnosis = chart.diagnosis || {
        primary: chart.cancer_type || chart.disease || null,
        stage: chart.stage || null,
      };
      setPatientData({
        ...chart,
        patientId: chart.patientId || patientIdFromUrl,
        demographics: {
          ...(chart.demographics || {}),
          name:
            chart.demographics?.name ||
            chart.full_name ||
            chart.name ||
            undefined,
        },
        diagnosis,
      });
    } catch (e) {
      setEhrError(e.message || 'Failed to load patient chart.');
      setPatientData(null);
    } finally {
      setIsLoadingEhr(false);
    }
  }, [patientIdFromUrl]);

  useEffect(() => {
    loadChart();
  }, [loadChart]);

  useEffect(() => {
    if (!localStorage.getItem('patient_record_workflow_completed')) {
      setShowWorkflowGuide(true);
    }
  }, []);

  const workflowSteps = useMemo(
    () => [
      { title: 'Review AI Insights', description: 'Start by reviewing the AI-generated insights at the top of the page.' },
      { title: 'Examine Patient Data', description: 'Review demographics, diagnosis, mutations and biomarkers.' },
      { title: 'Run Quick Intake', description: 'Add tumor context if the chart has none; unmeasured values stay unmeasured.' },
      { title: 'Launch Tumor Board', description: 'Open the Molecular Tumor Board for Therapy Fit v4 and trial matching.' },
      { title: 'Manage Follow-ups', description: 'Review and create follow-up tasks for comprehensive care.' },
    ],
    [],
  );

  const patientLabel =
    patientData?.demographics?.name || patientData?.full_name || `Patient ID: ${patientIdFromUrl || 'N/A'}`;

  return (
    <div className="container mx-auto p-6 min-h-screen">
      <div className="flex justify-between items-center mb-6">
        <button onClick={() => navigate(-1)} className="bg-gray-100 hover:bg-gray-200 text-gray-800 font-bold py-2 px-4 rounded">
          &larr; Back
        </button>
        <div className="flex items-center space-x-4">
          <InteractiveGuide.Hint
            text="Toggle workflow guidance to see step-by-step instructions for patient analysis"
            position="left"
          >
            <button
              onClick={() => setShowWorkflowGuide(!showWorkflowGuide)}
              className="bg-green-600 hover:bg-green-700 text-white px-4 py-2 rounded-lg text-sm font-medium transition-colors"
            >
              {showWorkflowGuide ? 'Hide Workflow' : 'Show Workflow Guide'}
            </button>
          </InteractiveGuide.Hint>
        </div>
      </div>

      {showWorkflowGuide && (
        <div className="mb-6">
          <InteractiveGuide.Flow
            title="Patient Analysis Workflow"
            steps={workflowSteps}
            currentStep={0}
            onStepComplete={(stepIndex) => {
              if (stepIndex === workflowSteps.length - 1) {
                localStorage.setItem('patient_record_workflow_completed', 'true');
                setShowWorkflowGuide(false);
              }
            }}
          />
        </div>
      )}

      <InteractiveGuide.Hint
        text="AI-generated insights specific to this patient, including clinical trial matches and treatment recommendations"
        position="bottom"
        persistent={false}
      >
        <AgentInsightWidget patientId={patientIdFromUrl} />
      </InteractiveGuide.Hint>

      <div className="flex justify-between items-center flex-wrap gap-4 mb-4">
        <RecordDetailsHeader recordName={patientLabel} />
        <div className="flex gap-3 flex-wrap">
          <Link
            to={`/hospital/tumor-board/${encodeURIComponent(patientIdFromUrl || '')}`}
            className="bg-indigo-600 hover:bg-indigo-700 text-white font-bold py-2 px-4 rounded transition duration-200"
          >
            Launch Molecular Tumor Board
          </Link>
          <button
            onClick={() => navigate(`/medical-records/${patientIdFromUrl}/research`)}
            className="bg-blue-600 hover:bg-blue-700 text-white font-bold py-2 px-4 rounded transition duration-200"
          >
            Research Portal
          </button>
          <button
            onClick={() => navigate(`/mutation-explorer/${patientIdFromUrl}`)}
            className="bg-purple-600 hover:bg-purple-700 text-white font-bold py-2 px-4 rounded transition duration-200"
          >
            Mutation Explorer
          </button>
          <button
            onClick={() => navigate(`/medical-records/${patientIdFromUrl}/tasks`)}
            className="bg-green-600 hover:bg-green-700 text-white font-bold py-2 px-4 rounded transition duration-200"
          >
            Follow-up Tasks
          </button>
        </div>
      </div>

      {patientIdFromUrl && (
        <ChartQuickIntake
          patientId={patientIdFromUrl}
          defaultCancerType={patientData?.diagnosis?.primary || ''}
          defaultStage={patientData?.diagnosis?.stage || ''}
          onSaved={loadChart}
          onProfileUpdated={() => loadChart()}
        />
      )}

      <hr className="my-6 border-gray-300" />

      <div className="w-full">
        <h2 className="text-xl font-semibold text-gray-800 mb-4">EHR Record &amp; CoPilot</h2>
        {isLoadingEhr ? (
          <div className="p-4 text-center">Loading chart...</div>
        ) : ehrError ? (
          <div className="p-4 text-center text-red-600">
            Error loading chart: {ehrError}{' '}
            <button onClick={loadChart} className="underline ml-2">Retry</button>
          </div>
        ) : patientData ? (
          <PatientRecordViewer patientData={patientData} />
        ) : (
          <div className="p-4 text-center text-gray-500">Chart not available for this patient.</div>
        )}
      </div>

      <TutorialTrigger tutorialType="patientRecord" showOnFirstVisit={true} position="bottom-right" />
    </div>
  );
};

export default SingleRecordDetails;
