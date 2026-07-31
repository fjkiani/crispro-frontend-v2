/**
 * RES-E2E-F2: Knowledge-Base client for the VUS coverage / KB-integration
 * components. Thin async wrapper over the backend KB endpoints with an
 * in-memory cache (getCacheStats is consumed by KBIntegrationDemo).
 *
 * Endpoints are best-effort: on network failure the methods resolve to a
 * structured "unavailable" payload rather than throwing, so the demo panels
 * render gracefully offline.
 */
import { API_ROOT } from './apiConfig';

const cache = new Map();

async function fetchJSON(path, params = {}) {
  const url = new URL(path, API_ROOT);
  Object.entries(params).forEach(([k, v]) => {
    if (v !== undefined && v !== null) url.searchParams.set(k, v);
  });
  const key = url.toString();
  if (cache.has(key)) return cache.get(key);

  let value;
  try {
    const res = await fetch(key, { headers: { Accept: 'application/json' } });
    if (!res.ok) throw new Error(`KB ${res.status}`);
    value = await res.json();
  } catch (err) {
    value = { available: false, error: String(err && err.message ? err.message : err) };
  }
  cache.set(key, value);
  return value;
}

const kbClient = {
  async getGeneInfo(geneSymbol) {
    return fetchJSON('/kb/gene', { gene: geneSymbol });
  },
  async getVariantInfo(gene, hgvsP) {
    return fetchJSON('/kb/variant', { gene, hgvs_p: hgvsP });
  },
  async getPathwayInfo(pathwayId) {
    return fetchJSON('/kb/pathway', { id: pathwayId });
  },
  getCacheStats() {
    return { size: cache.size, keys: Array.from(cache.keys()) };
  },
  clearCache() {
    cache.clear();
  },
};

export default kbClient;
