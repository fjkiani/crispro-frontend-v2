import React from 'react';
import { Typography } from '@mui/material';

/**
 * Compact source attribution line for therapy-fit / drug-detail cards.
 */
export default function SourceSlug({ source, detail, sx }) {
  const text = [source, detail].filter(Boolean).join(' · ');
  if (!text) return null;
  return (
    <Typography
      variant="caption"
      color="text.secondary"
      sx={{ fontFamily: 'ui-monospace, SFMono-Regular, Menlo, monospace', ...sx }}
    >
      {text}
    </Typography>
  );
}
