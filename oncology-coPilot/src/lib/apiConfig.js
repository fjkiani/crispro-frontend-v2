/**
 * Central API/WebSocket base-URL config.
 *
 * Resolution order for HTTP:
 *   1. VITE_API_ROOT
 *   2. VITE_BACKEND_API_URL  (legacy alias documented in older env.example)
 *   3. '' in DEV (Vite proxy /api → backend)
 *   4. production Render backend URL
 *
 * WebSocket:
 *   VITE_WS_ROOT, else derived from API_ROOT (http→ws), else /ws in DEV.
 */

const PRODUCTION_API_ROOT = 'https://crispro-backend-v2-1.onrender.com';

function resolveApiRoot() {
  const fromEnv =
    import.meta.env.VITE_API_ROOT ||
    import.meta.env.VITE_BACKEND_API_URL ||
    '';
  if (fromEnv) return String(fromEnv).replace(/\/$/, '');
  if (import.meta.env.DEV) return '';
  return PRODUCTION_API_ROOT;
}

const API_ROOT = resolveApiRoot();

function resolveWsRoot() {
  if (import.meta.env.VITE_WS_ROOT) {
    return String(import.meta.env.VITE_WS_ROOT).replace(/\/$/, '');
  }
  if (import.meta.env.VITE_WEBSOCKET_URL) {
    return String(import.meta.env.VITE_WEBSOCKET_URL).replace(/\/$/, '');
  }
  if (!API_ROOT) {
    // Dev proxy: relative /ws
    if (typeof window !== 'undefined' && window.location) {
      const proto = window.location.protocol === 'https:' ? 'wss:' : 'ws:';
      return `${proto}//${window.location.host}`;
    }
    return 'ws://127.0.0.1:8000';
  }
  return API_ROOT.replace(/^http/, 'ws');
}

const WS_ROOT = resolveWsRoot();

/**
 * Build an absolute API URL. When API_ROOT is '' (dev proxy), returns a
 * root-relative path so Vite can forward /api and /ws.
 */
export function apiUrl(path = '') {
  const p = path.startsWith('/') ? path : `/${path}`;
  return `${API_ROOT}${p}`;
}

export { API_ROOT, WS_ROOT, PRODUCTION_API_ROOT };
export default { API_ROOT, WS_ROOT, apiUrl };
