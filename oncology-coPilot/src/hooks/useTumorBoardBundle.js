import { useQuery } from '@tanstack/react-query';
import { API_ROOT } from '../lib/apiConfig';
import { getAuthToken } from '../utils/authSession';
import { fingerprintLocalInputs } from '../utils/ayeshaBundleSessionPersistence';
import {
  getAyeshaTherapyFitScenariosUrl,
  mergeTherapyFitBundleWithScenarios,
} from '../utils/ayeshaApi';

async function fetchTumorBoardBundle({
  level = 'l1',
  scenarioId = null,
  l3ScenarioId = null,
  includeSyntheticLethality = true,
  ctdnaStatusOverride = null,
  efficacyMode = 'comprehensive', // 'fast' | 'comprehensive'
} = {}) {
  const token = getAuthToken();
  const headers = { 'Content-Type': 'application/json' };
  if (token) headers['Authorization'] = `Bearer ${token}`;

  const params = new URLSearchParams();
  params.set('level', String(level || 'l1'));
  if (scenarioId) params.set('scenario_id', String(scenarioId));
  if (l3ScenarioId) params.set('l3_scenario_id', String(l3ScenarioId));
  params.set('include_synthetic_lethality', includeSyntheticLethality ? 'true' : 'false');
  if (ctdnaStatusOverride) params.set('ctdna_status_override', String(ctdnaStatusOverride));
  if (efficacyMode) params.set('efficacy_mode', String(efficacyMode));

  // Server body stays empty — browser local biomarker drafts are NOT silently merged into rankings.
  // Local input changes only bust client cache via fingerprintLocalInputs() in the query key.
  const bundleUrl = `${API_ROOT}/api/ayesha/therapy-fit/bundle?${params.toString()}`;
  const scenariosUrl = getAyeshaTherapyFitScenariosUrl();

  const [bundleRes, scenariosRes] = await Promise.all([
    fetch(bundleUrl, {
      method: 'POST',
      headers,
      body: JSON.stringify({}),
    }),
    fetch(scenariosUrl, { headers }),
  ]);

  if (!bundleRes.ok) {
    const txt = await bundleRes.text().catch(() => '');
    throw new Error(
      `Failed to load tumor board bundle: ${bundleRes.status} ${bundleRes.statusText}${txt ? ` — ${txt}` : ''}`
    );
  }
  if (!scenariosRes.ok) {
    const txt = await scenariosRes.text().catch(() => '');
    throw new Error(
      `Failed to load therapy-fit scenarios: ${scenariosRes.status} ${scenariosRes.statusText}${txt ? ` — ${txt}` : ''}`
    );
  }

  const bundleData = await bundleRes.json();
  const scenariosData = await scenariosRes.json();
  return mergeTherapyFitBundleWithScenarios(bundleData, scenariosData);
}

export function useTumorBoardBundle(
  {
    level = 'l1',
    scenarioId = null,
    l3ScenarioId = null,
    includeSyntheticLethality = true,
    ctdnaStatusOverride = null,
    efficacyMode = 'comprehensive',
  } = {},
  options = {}
) {
  return useQuery({
    queryKey: [
      'tumor-board-bundle',
      fingerprintLocalInputs(),
      { level, scenarioId, l3ScenarioId, includeSyntheticLethality, ctdnaStatusOverride, efficacyMode },
    ],
    queryFn: () =>
      fetchTumorBoardBundle({
        level,
        scenarioId,
        l3ScenarioId,
        includeSyntheticLethality,
        ctdnaStatusOverride,
        efficacyMode,
      }),
    staleTime: 30 * 1000,
    refetchOnWindowFocus: false,
    refetchOnReconnect: false,
    retry: 1,
    ...options,
  });
}

