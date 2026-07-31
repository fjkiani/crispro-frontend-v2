/**
 * Central API/WebSocket base-URL config.
 *
 * Historically this file was gitignored (local-only), which meant any fresh
 * clone could not resolve `../lib/apiConfig` and `vite build` failed. It is
 * now committed so the production build is reproducible.
 *
 * Convention (matches ClinicalGenomicsCommandCenter + context/index.jsx):
 *   VITE_API_ROOT -> HTTP API base   (default http://127.0.0.1:8000)
 *   VITE_WS_ROOT  -> WebSocket base  (default derived from API_ROOT, ws scheme)
 */

const API_ROOT = import.meta.env.VITE_API_ROOT || 'http://127.0.0.1:8000';

// Derive a ws(s) default from the HTTP root when VITE_WS_ROOT is not set.
const _wsDefault = API_ROOT.replace(/^http/, 'ws');
const WS_ROOT = import.meta.env.VITE_WS_ROOT || _wsDefault;

export { API_ROOT, WS_ROOT };
export default { API_ROOT, WS_ROOT };
