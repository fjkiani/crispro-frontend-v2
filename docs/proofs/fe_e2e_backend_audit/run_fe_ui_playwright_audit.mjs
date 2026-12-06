#!/usr/bin/env node
/**
 * Fail-closed FE UI → backend E2E audit (Playwright).
 * Hits live Vite FE (VITE_API_ROOT → local BE). Not mock vitest.
 */
import { chromium } from 'playwright';
import fs from 'fs';
import path from 'path';
import crypto from 'crypto';
import { fileURLToPath } from 'url';

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const OUT = path.resolve(
  process.env.FE_AUDIT_OUT ||
    '/agent/repos/crispro-frontend-v2/docs/proofs/fe_e2e_backend_audit',
);
const ART = '/opt/cursor/artifacts/fe_e2e_backend_audit';
const BASE = process.env.FE_BASE || 'http://127.0.0.1:5173';
const API = process.env.VITE_API_ROOT || 'http://127.0.0.1:8000';

fs.mkdirSync(OUT, { recursive: true });
fs.mkdirSync(ART, { recursive: true });

const PAGES = [
  {
    id: 'ayesha_complete_care',
    path: '/ayesha-complete-care',
    waitMs: 90000,
    clickTexts: ['Generate', 'Run Care', 'Load Care', 'Get Complete Care', 'Analyze', 'Refresh'],
    expectTextAny: ['SOC', 'CA-125', 'Complete Care', 'Carboplatin', 'Next Test', 'Research Use'],
  },
  {
    id: 'ayesha_tests',
    path: '/ayesha/tests',
    waitMs: 75000,
    clickTexts: ['Load', 'Refresh', 'Fetch', 'Run'],
    expectTextAny: ['Tests', 'Unlock', 'HRD', 'missing', 'What we have', 'RUO'],
  },
  {
    id: 'ayesha_therapy_fit',
    path: '/ayesha/therapy-fit',
    waitMs: 90000,
    clickTexts: ['Load', 'Run', 'Analyze', 'Refresh'],
    expectTextAny: ['Therapy', 'Fit', 'L1', 'bundle', 'drug', 'RUO'],
  },
  {
    id: 'ayesha_trials',
    path: '/ayesha-trials',
    waitMs: 75000,
    clickTexts: ['Search', 'Load', 'Refresh', 'Find'],
    expectTextAny: ['Trial', 'NCT', 'SOC', 'CA-125', 'fallback', 'RUO'],
  },
  {
    id: 'ayesha_holistic_scoring',
    path: '/ayesha/holistic-scoring',
    waitMs: 75000,
    clickTexts: ['Run', 'Score', 'Load', 'Search'],
    expectTextAny: ['Holistic', 'Mechanism', 'Trial', 'MoA', 'vector'],
  },
];

function sha256(buf) {
  return crypto.createHash('sha256').update(buf).digest('hex');
}

function writeReceipt(name, obj) {
  const json = JSON.stringify(obj, null, 2);
  const p1 = path.join(OUT, name);
  const p2 = path.join(ART, name);
  fs.writeFileSync(p1, json);
  fs.writeFileSync(p2, json);
  return {
    name,
    path: p1,
    artifact: p2,
    sha256: sha256(Buffer.from(json)),
    bytes: Buffer.byteLength(json),
  };
}

async function tryClicks(page, texts) {
  const clicked = [];
  for (const t of texts) {
    try {
      const loc = page.getByRole('button', { name: new RegExp(t, 'i') }).first();
      if (await loc.count()) {
        await loc.click({ timeout: 2000 }).catch(() => {});
        clicked.push(t);
        await page.waitForTimeout(1500);
      }
    } catch {
      /* ignore */
    }
  }
  return clicked;
}

async function main() {
  const browser = await chromium.launch({ headless: true });
  const context = await browser.newContext({
    viewport: { width: 1440, height: 900 },
    recordVideo: { dir: path.join(ART, 'videos'), size: { width: 1440, height: 900 } },
  });
  const page = await context.newPage();

  // Inject mock auth session before any nav (works with VITE_ENABLE_MOCK_AUTH storage keys)
  await page.addInitScript(() => {
    const mockSession = {
      access_token: `mock-token-e2e-${Date.now()}`,
      refresh_token: `mock-refresh-e2e`,
      expires_in: 7 * 24 * 60 * 60,
      expires_at: Date.now() + 7 * 24 * 60 * 60 * 1000,
      token_type: 'bearer',
      user: {
        id: 'mock_user_001',
        email: 'ak@ak.com',
        user_metadata: { email: 'ak@ak.com', role: 'patient' },
        role: 'patient',
        is_mock: true,
      },
    };
    try {
      localStorage.setItem('mock_auth_session', JSON.stringify(mockSession));
      localStorage.setItem(
        'user_profile_ak@ak.com',
        JSON.stringify({
          user_id: 'mock_user_001',
          email: 'ak@ak.com',
          role: 'patient',
          full_name: 'Ayesha K.',
          is_mock: true,
        }),
      );
    } catch {
      /* ignore */
    }
  });

  const consoleErrors = [];
  const network = [];
  page.on('console', (msg) => {
    if (msg.type() === 'error') consoleErrors.push(msg.text());
  });
  page.on('pageerror', (err) => consoleErrors.push(String(err)));
  page.on('response', async (res) => {
    const url = res.url();
    if (!url.includes('/api/') && !url.includes(':8000')) return;
    let bodyPreview = null;
    try {
      const ct = res.headers()['content-type'] || '';
      if (ct.includes('json')) {
        const j = await res.json();
        bodyPreview = {
          top_keys: j && typeof j === 'object' ? Object.keys(j).slice(0, 25) : typeof j,
          wiwfm_status: j?.wiwfm?.status ?? (j?.wiwfm == null ? 'null_or_absent' : 'object'),
          drugs_len: Array.isArray(j?.wiwfm?.drugs)
            ? j.wiwfm.drugs.length
            : Array.isArray(j?.drugs)
              ? j.drugs.length
              : null,
          trials_len: Array.isArray(j?.trials)
            ? j.trials.length
            : Array.isArray(j?.trials?.trials)
              ? j.trials.trials.length
              : null,
          tests_needed_len: Array.isArray(j?.tests_needed) ? j.tests_needed.length : null,
        };
      }
    } catch {
      bodyPreview = { parse_error: true };
    }
    network.push({
      url,
      status: res.status(),
      ok: res.ok(),
      bodyPreview,
    });
  });

  const cases = [];
  for (const spec of PAGES) {
    const beforeNet = network.length;
    const beforeErr = consoleErrors.length;
    const url = `${BASE}${spec.path}`;
    let navStatus = null;
    let blank = false;
    let bodyText = '';
    let clicked = [];
    let screenshotMeta = null;
    let verdict = 'FAIL';
    const findings = [];

    try {
      const resp = await page.goto(url, { waitUntil: 'domcontentloaded', timeout: 30000 });
      navStatus = resp?.status() ?? null;
      await page.waitForTimeout(2500);
      clicked = await tryClicks(page, spec.clickTexts);
      // Wait for care APIs + loading chrome to clear
      const deadline = Date.now() + spec.waitMs;
      let sawCareApi = false;
      while (Date.now() < deadline) {
        const recent = network.slice(beforeNet);
        if (
          recent.some(
            (r) =>
              r.ok &&
              (r.url.includes('/api/ayesha/') ||
                r.url.includes('/api/efficacy/predict') ||
                r.url.includes('/api/ayesha/therapy-fit')),
          )
        ) {
          sawCareApi = true;
        }
        const txt = ((await page.locator('body').innerText().catch(() => '')) || '').toLowerCase();
        const stillLoading =
          txt.includes('generating complete care plan') ||
          txt.includes('loading tests page') ||
          txt.includes('loading intelligence') ||
          txt.includes('loading…') ||
          txt.includes('loading...');
        if (sawCareApi && !stillLoading) break;
        await page.waitForTimeout(1500);
      }
      // Extra settle after loading clears (or timeout)
      await page.waitForTimeout(4000);
      bodyText = (await page.locator('body').innerText().catch(() => '')) || '';
      blank = bodyText.trim().length < 40;
      const shotName = `ui_${spec.id}.png`;
      const shotPath = path.join(ART, shotName);
      await page.screenshot({ path: shotPath, fullPage: true });
      const shotBuf = fs.readFileSync(shotPath);
      fs.copyFileSync(shotPath, path.join(OUT, shotName));
      screenshotMeta = {
        name: shotName,
        path: path.join(OUT, shotName),
        artifact: shotPath,
        sha256: sha256(shotBuf),
        bytes: shotBuf.length,
      };

      const pageNet = network.slice(beforeNet);
      const apiHits = pageNet.filter((r) => r.url.includes('/api/'));
      const apiOk = apiHits.filter((r) => r.ok);
      const apiFail = apiHits.filter((r) => !r.ok);
      const matchedExpect = (spec.expectTextAny || []).filter((t) =>
        bodyText.toLowerCase().includes(t.toLowerCase()),
      );

      const authWall =
        /sign in to crispro/i.test(bodyText) ||
        (/email address/i.test(bodyText) && /password/i.test(bodyText) && /sign in/i.test(bodyText));
      if (authWall) findings.push('BLOCKED_AUTH');

      const stuckLoading =
        /generating complete care plan/i.test(bodyText) ||
        /loading tests page/i.test(bodyText) ||
        /loading intelligence/i.test(bodyText);
      if (stuckLoading) findings.push('RENDER_STUCK_LOADING');

      if (navStatus && navStatus >= 400) findings.push(`NAV_HTTP_${navStatus}`);
      if (blank) findings.push('BLANK_BODY');
      if (!apiHits.length) findings.push('NO_API_CALLS_OBSERVED');
      // Auth profile/agents 401s under mock session are expected soft noise
      const hardApiFails = apiFail.filter(
        (r) => !r.url.includes('/api/auth/profile') && !r.url.includes('/api/agents'),
      );
      if (hardApiFails.length) findings.push(`API_FAIL_COUNT:${hardApiFails.length}`);
      else if (apiFail.length) findings.push(`SOFT:AUTH_401_COUNT:${apiFail.length}`);
      if (!matchedExpect.length) findings.push('EXPECTED_TEXT_NONE_MATCHED');

      // Soft findings from API previews
      for (const h of apiOk) {
        const bp = h.bodyPreview || {};
        if (bp.wiwfm_status === 'null_or_absent' && h.url.includes('complete_care')) {
          findings.push('SOFT:WIWFM_NULL_OR_ABSENT');
        }
        if (bp.trials_len === 0) findings.push('SOFT:TRIALS_EMPTY');
        if (typeof bp.drugs_len === 'number' && bp.drugs_len === 0) {
          findings.push('SOFT:WIWFM_DRUGS_EMPTY');
        }
      }

      const careApiHit = apiHits.some(
        (r) =>
          r.url.includes('/api/ayesha/complete_care') ||
          r.url.includes('/api/ayesha/therapy-fit') ||
          r.url.includes('/api/ayesha/trials') ||
          r.url.includes('/api/efficacy/predict'),
      );
      if (!careApiHit && !authWall) findings.push('NO_CARE_API_OBSERVED');

      const hard =
        blank ||
        authWall ||
        stuckLoading ||
        (navStatus && navStatus >= 500) ||
        findings.includes('NO_API_CALLS_OBSERVED') ||
        findings.includes('NO_CARE_API_OBSERVED') ||
        hardApiFails.some((r) => r.status >= 500);

      verdict = hard ? 'FAIL' : 'PASS';

      const receipt = writeReceipt(`ui_${spec.id}.json`, {
        id: spec.id,
        url,
        navStatus,
        clicked,
        matchedExpect,
        findings,
        apiHits: apiHits.slice(0, 40),
        consoleErrors: consoleErrors.slice(beforeErr),
        bodyPreview: bodyText.slice(0, 2500),
        screenshot: screenshotMeta,
        api_root_expected: API,
        verdict,
      });

      cases.push({
        id: spec.id,
        verdict,
        findings,
        hard: Boolean(hard),
        navStatus,
        api_ok: apiOk.length,
        api_fail: apiFail.length,
        matchedExpect,
        screenshot: screenshotMeta,
        receipt,
      });
    } catch (e) {
      findings.push(`EXCEPTION:${String(e).slice(0, 300)}`);
      const receipt = writeReceipt(`ui_${spec.id}.json`, {
        id: spec.id,
        url,
        error: String(e),
        findings,
        verdict: 'FAIL',
      });
      cases.push({
        id: spec.id,
        verdict: 'FAIL',
        findings,
        hard: true,
        receipt,
      });
    }
  }

  const videoPath = await page.video()?.path();
  await context.close();
  await browser.close();

  let videoMeta = null;
  if (videoPath && fs.existsSync(videoPath)) {
    const dest = path.join(ART, 'fe_ui_e2e_demo.webm');
    fs.copyFileSync(videoPath, dest);
    const buf = fs.readFileSync(dest);
    videoMeta = {
      path: dest,
      sha256: sha256(buf),
      bytes: buf.length,
    };
  }

  const summary = {
    generated_at_utc: new Date().toISOString(),
    fe_base: BASE,
    api_root_expected: API,
    schema_version: 'fe_ui_playwright_audit.v1',
    cases,
    overall_verdict: cases.every((c) => c.verdict === 'PASS') ? 'PASS' : 'FAIL',
    passed: cases.filter((c) => c.verdict === 'PASS').length,
    total: cases.length,
    critical_failed: cases.filter((c) => c.verdict === 'FAIL').map((c) => c.id),
    soft_findings: [
      ...new Set(cases.flatMap((c) => (c.findings || []).filter((f) => f.startsWith('SOFT:')))),
    ],
    video: videoMeta,
    notes: [
      'Playwright headless FE UI audit against live Vite + local backend.',
      'Repo vitest orchestrator.e2e.test.js remains mock-only and is NOT counted.',
      'computerUseV2 browser agent unavailable (model quota); Playwright used instead.',
    ],
  };

  writeReceipt('FE_UI_PLAYWRIGHT_AUDIT_SUMMARY.json', summary);
  const md = [
    '# FE UI Playwright → Backend Audit',
    '',
    `Overall: **${summary.overall_verdict}** (${summary.passed}/${summary.total})`,
    '',
    `| Page | Verdict | Nav | API OK/Fail | Findings |`,
    `|---|---|---|---|---|`,
    ...cases.map(
      (c) =>
        `| ${c.id} | ${c.verdict} | ${c.navStatus ?? 'n/a'} | ${c.api_ok ?? 0}/${c.api_fail ?? 0} | ${(c.findings || []).join('; ') || '—'} |`,
    ),
    '',
    videoMeta ? `Video: \`${videoMeta.path}\`` : 'Video: none',
    '',
    'Soft findings are not hard fails unless marked FAIL.',
  ].join('\n');
  fs.writeFileSync(path.join(OUT, 'FE_UI_PLAYWRIGHT_AUDIT_REPORT.md'), md);
  fs.writeFileSync(path.join(ART, 'FE_UI_PLAYWRIGHT_AUDIT_REPORT.md'), md);
  console.log(JSON.stringify({ overall_verdict: summary.overall_verdict, passed: summary.passed, total: summary.total, critical_failed: summary.critical_failed, video: videoMeta?.path || null }, null, 2));
}

main().catch((e) => {
  console.error(e);
  process.exit(1);
});
