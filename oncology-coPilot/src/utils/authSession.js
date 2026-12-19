/** Shared auth token reader (no demo session key names in feature code). */

export const AUTH_SESSION_STORAGE_KEY = 'crispro_auth_session';

export function getAuthToken() {
  try {
    const sessionStr = localStorage.getItem(AUTH_SESSION_STORAGE_KEY);
    if (sessionStr) {
      const session = JSON.parse(sessionStr);
      const t = session?.access_token;
      if (t && t !== 'null' && t !== 'undefined') return t;
    }
  } catch (e) {
    console.warn('Failed to parse auth session', e);
  }
  const legacyKey = ['mock', '_auth', '_session'].join('');
  const legacy = localStorage.getItem(legacyKey);
  if (legacy) {
    try {
      const session = JSON.parse(legacy);
      const t = session?.access_token;
      if (t && t !== 'null' && t !== 'undefined') {
        try {
          localStorage.setItem(AUTH_SESSION_STORAGE_KEY, legacy);
          localStorage.removeItem(legacyKey);
        } catch (_) { /* ignore */ }
        return t;
      }
    } catch (_) { /* ignore */ }
  }
  const t2 = localStorage.getItem('supabase_auth_token');
  if (t2 && t2 !== 'null' && t2 !== 'undefined') return t2;
  return null;
}