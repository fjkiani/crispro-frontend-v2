/**
 * DoorStateBlacklistPanel — surfaces Therapy Fit v4 bundle keys:
 *   door_state, ranked_drugs, contraindicated_blacklist, sae_next_hit_trajectory
 *
 * Callouts:
 *   - Olaparib genotype falsification (blacklist)
 *   - Vismodegib Door-2 block
 */
import React from 'react';
import {
  Alert,
  Box,
  Chip,
  Paper,
  Stack,
  Table,
  TableBody,
  TableCell,
  TableHead,
  TableRow,
  Typography,
} from '@mui/material';

function drugName(entry) {
  if (!entry) return '';
  if (typeof entry === 'string') return entry;
  return entry.drug || entry.name || entry.drug_name || entry.id || String(entry);
}

function blacklistReason(entry) {
  if (!entry || typeof entry === 'string') return '';
  return (
    entry.reason ||
    entry.rationale ||
    entry.blacklist_reason ||
    entry.note ||
    entry.door ||
    ''
  );
}

function normalizeList(raw) {
  if (!raw) return [];
  if (Array.isArray(raw)) return raw;
  if (typeof raw === 'object') return Object.values(raw);
  return [];
}

export default function DoorStateBlacklistPanel({ bundle }) {
  if (!bundle) return null;

  const doorState =
    bundle.door_state ||
    bundle.therapy_fit_v4?.door_state ||
    bundle.levels?.L1?.door_state ||
    null;

  const ranked = normalizeList(
    bundle.ranked_drugs ||
      bundle.therapy_fit_v4?.ranked_drugs ||
      bundle.levels?.L1?.ranked_drugs ||
      bundle.levels?.L1?.efficacy?.drugs
  );

  const blacklist = normalizeList(
    bundle.contraindicated_blacklist ||
      bundle.therapy_fit_v4?.contraindicated_blacklist ||
      bundle.levels?.L1?.contraindicated_blacklist
  );

  const trajectory =
    bundle.sae_next_hit_trajectory ||
    bundle.therapy_fit_v4?.sae_next_hit_trajectory ||
    bundle.levels?.L1?.sae_next_hit_trajectory ||
    null;

  if (!doorState && ranked.length === 0 && blacklist.length === 0 && !trajectory) {
    return null;
  }

  const blacklistNames = blacklist.map(drugName);
  const hasOlaparib = blacklistNames.some((n) => /olaparib/i.test(n));
  const hasVismodegib = blacklistNames.some((n) => /vismodegib/i.test(n));
  const doorLabel =
    typeof doorState === 'string'
      ? doorState
      : doorState?.state || doorState?.door || doorState?.label || JSON.stringify(doorState);

  return (
    <Paper elevation={0} sx={{ p: 2.5, borderRadius: 2, border: '1px solid', borderColor: 'divider' }}>
      <Stack spacing={2}>
        <Box sx={{ display: 'flex', alignItems: 'center', gap: 1, flexWrap: 'wrap' }}>
          <Typography variant="h6" sx={{ fontWeight: 700 }}>
            Therapy Fit v4 — Door &amp; Blacklist
          </Typography>
          {doorLabel && (
            <Chip
              label={`door_state: ${doorLabel}`}
              color={String(doorLabel).toUpperCase().includes('2') ? 'warning' : 'success'}
              size="small"
            />
          )}
        </Box>

        {(hasOlaparib || hasVismodegib) && (
          <Alert severity="warning" sx={{ borderRadius: 2 }}>
            {hasOlaparib && (
              <Typography variant="body2" sx={{ fontWeight: 600 }}>
                Olaparib is on contraindicated_blacklist (genotype falsification / PARP gate).
              </Typography>
            )}
            {hasVismodegib && (
              <Typography variant="body2" sx={{ fontWeight: 600, mt: hasOlaparib ? 0.75 : 0 }}>
                Vismodegib is blocked for Door-2 (contraindicated_blacklist).
              </Typography>
            )}
          </Alert>
        )}

        {ranked.length > 0 && (
          <Box>
            <Typography variant="subtitle2" sx={{ mb: 1, fontWeight: 700 }}>
              ranked_drugs ({ranked.length})
            </Typography>
            <Table size="small">
              <TableHead>
                <TableRow>
                  <TableCell>#</TableCell>
                  <TableCell>Drug</TableCell>
                  <TableCell>Score</TableCell>
                  <TableCell>Note</TableCell>
                </TableRow>
              </TableHead>
              <TableBody>
                {ranked.slice(0, 12).map((d, i) => (
                  <TableRow key={`${drugName(d)}-${i}`}>
                    <TableCell>{i + 1}</TableCell>
                    <TableCell>{drugName(d)}</TableCell>
                    <TableCell>
                      {d?.score ?? d?.efficacy_score ?? d?.confidence ?? d?.composite_score ?? '—'}
                    </TableCell>
                    <TableCell>
                      {d?.evidence_tier || d?.door || d?.action_label || '—'}
                    </TableCell>
                  </TableRow>
                ))}
              </TableBody>
            </Table>
          </Box>
        )}

        {blacklist.length > 0 && (
          <Box>
            <Typography variant="subtitle2" sx={{ mb: 1, fontWeight: 700 }}>
              contraindicated_blacklist ({blacklist.length})
            </Typography>
            <Stack direction="row" spacing={1} flexWrap="wrap" useFlexGap>
              {blacklist.map((entry, i) => {
                const name = drugName(entry);
                const reason = blacklistReason(entry);
                const hot = /olaparib|vismodegib/i.test(name);
                return (
                  <Chip
                    key={`${name}-${i}`}
                    label={reason ? `${name}: ${reason}` : name}
                    color={hot ? 'error' : 'default'}
                    variant={hot ? 'filled' : 'outlined'}
                    size="small"
                    sx={{ mb: 0.5 }}
                  />
                );
              })}
            </Stack>
          </Box>
        )}

        {trajectory && (
          <Box>
            <Typography variant="subtitle2" sx={{ mb: 1, fontWeight: 700 }}>
              sae_next_hit_trajectory
            </Typography>
            {Array.isArray(trajectory) ? (
              <Stack spacing={0.75}>
                {trajectory.slice(0, 8).map((hit, i) => (
                  <Typography key={i} variant="body2" color="text.secondary">
                    {typeof hit === 'string'
                      ? hit
                      : hit?.label || hit?.gene || hit?.feature || JSON.stringify(hit)}
                  </Typography>
                ))}
              </Stack>
            ) : typeof trajectory === 'object' ? (
              <Typography variant="body2" component="pre" sx={{ m: 0, whiteSpace: 'pre-wrap', fontSize: 12 }}>
                {JSON.stringify(trajectory, null, 2)}
              </Typography>
            ) : (
              <Typography variant="body2">{String(trajectory)}</Typography>
            )}
          </Box>
        )}
      </Stack>
    </Paper>
  );
}
