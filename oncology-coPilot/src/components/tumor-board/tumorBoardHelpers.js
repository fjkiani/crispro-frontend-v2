export function drugName(entry) {
  if (!entry) return '';
  if (typeof entry === 'string') return entry;
  return entry.drug || entry.name || entry.drug_name || '';
}

export function blacklistSet(v4Data) {
  const raw =
    v4Data?.blacklisted_drugs ||
    v4Data?.contraindicated_blacklist ||
    v4Data?.therapy_fit_v4?.blacklisted_drugs ||
    [];
  const list = Array.isArray(raw) ? raw : Object.values(raw || {});
  const set = new Set();
  list.forEach((x) => {
    const n = drugName(x).toLowerCase();
    if (n) set.add(n);
  });
  return set;
}

export function defaultTherapy(v4Data) {
  const ranked = v4Data?.ranked_drugs || v4Data?.therapy_fit_v4?.ranked_drugs || [];
  const blocked = blacklistSet(v4Data);
  for (const row of Array.isArray(ranked) ? ranked : []) {
    const name = drugName(row);
    if (name && !blocked.has(name.toLowerCase())) return name;
  }
  return drugName(ranked[0]) || '';
}

export function doorStateFromV4(v4Data) {
  return (
    v4Data?.active_door?.door ||
    v4Data?.active_door ||
    v4Data?.door_state ||
    v4Data?.therapy_fit_v4?.active_door ||
    ''
  );
}

export function normalizeHistory(body) {
  if (Array.isArray(body)) return body;
  if (Array.isArray(body?.decisions)) return body.decisions;
  if (Array.isArray(body?.items)) return body.items;
  return [];
}

export function buildMtbPacket(fields) {
  const {
    patientId, attending, therapy, trialNct, door, rationale, orderedTests,
    pgxClearance, status, patientChart, v4Data,
  } = fields;
  return [
    '# Molecular Tumor Board Packet (RUO)',
    '',
    '**Research Use Only.** Not for clinical decision-making without physician review.',
    '',
    `Patient ID: ${patientId || '—'}`,
    `Attending: ${attending || '—'}`,
    `Consensus: ${status || '—'}`,
    `Selected therapy: ${therapy || '—'}`,
    `Trial NCT: ${trialNct || '—'}`,
    `Door state: ${door || '—'}`,
    `PGx clearance: ${pgxClearance || '—'}`,
    '',
    '## Rationale',
    rationale || '—',
    '',
    '## Ordered tests',
    ...(orderedTests?.length ? orderedTests.map((t) => `- ${t}`) : ['- (none)']),
    '',
    '## Context (API fields only)',
    `- Diagnosis: ${patientChart?.diagnosis || patientChart?.disease || '—'}`,
    `- v4 ranked count: ${Array.isArray(v4Data?.ranked_drugs) ? v4Data.ranked_drugs.length : '—'}`,
    '',
    '---',
    '_Generated from CrisPRO tumor board sign-off panel._',
  ].join('\n');
}