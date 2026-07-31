import React from 'react';
import { Box, Alert } from '@mui/material';
import ResistanceAlertBanner from '../ResistanceAlertBanner';
import ResistancePlaybook from '../ResistancePlaybook';
import AyeshaSAEFeaturesCard from '../AyeshaSAEFeaturesCard';
import ResistanceProphetPanel from '../ResistanceProphetPanel';

const ResistanceTab = ({ resistanceAlert, resistancePlaybook, resistancePrediction, saeFeatures }) => {
  return (
    <Box>
      {/* Resistance Alert */}
      {resistanceAlert && (
        <Box mb={3}>
          <ResistanceAlertBanner resistance_alert={resistanceAlert} />
        </Box>
      )}

      {/* Resistance Playbook */}
      {resistancePlaybook ? (
        <Box mb={3}>
          <ResistancePlaybook resistance_playbook={resistancePlaybook} />
        </Box>
      ) : (
        <Alert severity="info" sx={{ mb: 3 }}>
          Resistance playbook requires tumor NGS data.
        </Alert>
      )}

      {/* Resistance Prophet — production panel (probability gauge, per-signal
          provenance badges, ctDNA prior disclosure, KELIM convergence, genomic
          drivers). Renders honest empty state when no prediction is present. */}
      <Box mb={3}>
        <ResistanceProphetPanel resistance_prediction={resistancePrediction} />
      </Box>

      {/* SAE Features */}
      {saeFeatures && saeFeatures.status !== 'awaiting_ngs' && (
        <Box mb={3}>
          <AyeshaSAEFeaturesCard sae_features={saeFeatures} />
        </Box>
      )}
    </Box>
  );
};

export default ResistanceTab;
