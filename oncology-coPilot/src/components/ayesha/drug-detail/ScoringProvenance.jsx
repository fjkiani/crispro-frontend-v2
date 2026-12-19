import React from 'react';
import { Box, Typography, Stack, Chip } from '@mui/material';
import SourceSlug from './SourceSlug';

/**
 * Lightweight scoring provenance panel for drug detail.
 */
export default function ScoringProvenance({ drug, provenance = {} }) {
  const score = drug?.score ?? drug?.efficacy_score ?? drug?.spe_score;
  const engine = provenance?.engine || provenance?.source || 'therapy-fit';
  const runId = provenance?.run_id || provenance?.runId;

  return (
    <Box sx={{ p: 2, border: '1px solid', borderColor: 'divider', borderRadius: 2 }}>
      <Typography variant="subtitle2" sx={{ fontWeight: 700, mb: 1 }}>
        Scoring provenance
      </Typography>
      <Stack direction="row" spacing={1} flexWrap="wrap" useFlexGap sx={{ mb: 1.5 }}>
        {score != null && <Chip size="small" label={`score ${Number(score).toFixed?.(3) ?? score}`} />}
        {drug?.name || drug?.drug ? <Chip size="small" variant="outlined" label={drug.name || drug.drug} /> : null}
        {engine ? <Chip size="small" variant="outlined" label={engine} /> : null}
      </Stack>
      <SourceSlug
        source={engine}
        detail={runId ? `run_id ${runId}` : 'L1 efficacy ranking'}
      />
    </Box>
  );
}
