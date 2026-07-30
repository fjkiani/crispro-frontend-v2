/**
 * MechanismFalsifiedBadge — red-outline badge + click-to-open panel.
 *
 * FE-PR-B, v0.4.0-alpha PLAN §3. Renders inside SlParpOpportunityCard.
 *
 * Triggered iff row.manuscript_claim_type === 'falsified_mechanism'.
 *
 * Data source (verified against the shipped AK MBD4-LOF bundle):
 *   payload.provenance.evidence_matrix.rows[axis=parp_inhibitors].falsification_narrative
 *
 * The AK narrative is 575 characters. Rendered VERBATIM (no truncation) inside
 * a focusable panel — NOT a tooltip, per PLAN a11y guard (screen readers do
 * not handle long-text tooltips well).
 *
 * Also renders a cross-link "See ATR/WEE1 row for recommended axis →" beneath
 * the narrative.
 */
import React, { useState, useCallback } from 'react';
import { Box, Chip, Collapse, IconButton, Typography } from '@mui/material';
import ExpandMoreIcon from '@mui/icons-material/ExpandMore';
import CancelIcon from '@mui/icons-material/Cancel';

const CLAIM_FALSIFIED = 'falsified_mechanism';

export function MechanismFalsifiedBadge({ claimType, narrative, onCrossLink }) {
  const [open, setOpen] = useState(false);

  const toggle = useCallback(() => setOpen((v) => !v), []);

  if (claimType !== CLAIM_FALSIFIED) {
    return null;
  }

  const hasNarrative = typeof narrative === 'string' && narrative.length > 0;

  return (
    <Box
      component="section"
      aria-label="Mechanism falsified"
      data-testid="mechanism-falsified-badge"
      sx={{
        mt: 1,
        p: 1,
        borderRadius: 2,
        border: '2px solid #dc2626',
        bgcolor: '#fef2f2',
      }}
    >
      <Box
        role="button"
        tabIndex={0}
        aria-label="Toggle falsification narrative panel"
        aria-expanded={open}
        onClick={toggle}
        onKeyDown={(e) => {
          if (e.key === 'Enter' || e.key === ' ') {
            e.preventDefault();
            toggle();
          }
        }}
        sx={{
          display: 'flex',
          alignItems: 'center',
          gap: 1,
          cursor: hasNarrative ? 'pointer' : 'default',
          '&:focus-visible': { outline: '2px solid #dc2626', outlineOffset: 2 },
        }}
      >
        <CancelIcon sx={{ color: '#dc2626' }} fontSize="small" />
        <Typography sx={{ fontWeight: 900, color: '#dc2626' }}>
          Mechanism falsified
        </Typography>
        <Chip
          size="small"
          label="Not recommended on this mechanism"
          variant="outlined"
          sx={{ color: '#dc2626', borderColor: '#dc2626' }}
        />
        {hasNarrative ? (
          <IconButton
            size="small"
            aria-hidden="true"
            tabIndex={-1}
            sx={{
              ml: 'auto',
              transform: open ? 'rotate(180deg)' : 'rotate(0deg)',
              transition: 'transform 0.15s',
            }}
          >
            <ExpandMoreIcon fontSize="small" />
          </IconButton>
        ) : null}
      </Box>

      {hasNarrative ? (
        <Collapse in={open} unmountOnExit>
          <Box
            data-testid="mechanism-falsified-panel"
            sx={{ mt: 1, p: 1, borderRadius: 2, bgcolor: '#ffffff', border: '1px solid #fecaca' }}
          >
            <Typography
              variant="body2"
              component="p"
              sx={{ color: '#7f1d1d', whiteSpace: 'pre-wrap' }}
              data-testid="mechanism-falsified-narrative"
            >
              {narrative}
            </Typography>
            <Typography
              variant="body2"
              component="button"
              onClick={() => (typeof onCrossLink === 'function' ? onCrossLink('atr_wee1') : null)}
              sx={{
                mt: 1,
                display: 'inline-block',
                color: '#0279EE',
                background: 'none',
                border: 'none',
                padding: 0,
                cursor: typeof onCrossLink === 'function' ? 'pointer' : 'default',
                fontWeight: 700,
                textDecoration: 'underline',
              }}
            >
              See ATR/WEE1 row for recommended axis →
            </Typography>
          </Box>
        </Collapse>
      ) : null}
    </Box>
  );
}

export default MechanismFalsifiedBadge;
