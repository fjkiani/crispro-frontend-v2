import React from 'react';
import { describe, it, expect, vi, beforeEach, afterEach } from 'vitest';
import { render, screen, waitFor } from '@testing-library/react';
import { MemoryRouter } from 'react-router-dom';
import fs from 'node:fs';
import path from 'node:path';
import Records from './index';

const jsonResponse = (body, ok = true, status = 200) => ({
  ok,
  status,
  text: async () => JSON.stringify(body),
});

describe('records roster', () => {
  let fetchMock;

  beforeEach(() => {
    fetchMock = vi.fn(async (url) => {
      if (String(url).includes('/api/patients')) {
        return jsonResponse({
          patients: [{ patient_id: 'PT-0041', full_name: 'Test Patient', cancer_type: 'ovarian_cancer_hgs', stage: 'IVB' }],
        });
      }
      if (String(url).includes('/api/population/triage_list')) {
        return jsonResponse({ data: [] });
      }
      return jsonResponse({}, false, 404);
    });
    vi.stubGlobal('fetch', fetchMock);
  });

  afterEach(() => {
    vi.unstubAllGlobals();
  });

  it('fetches GET /api/patients and renders the roster', async () => {
    render(
      <MemoryRouter>
        <Records />
      </MemoryRouter>,
    );

    await waitFor(() => expect(screen.getByText('Test Patient')).toBeInTheDocument());

    const urls = fetchMock.mock.calls.map(([u]) => String(u));
    expect(urls.some((u) => /\/api\/patients$/.test(u))).toBe(true);
    const patientsCall = fetchMock.mock.calls.find(([u]) => /\/api\/patients$/.test(String(u)));
    expect(patientsCall[1]?.method ?? 'GET').toBe('GET');
  });

  it('never calls dummy@example.com or drizzle', async () => {
    render(
      <MemoryRouter>
        <Records />
      </MemoryRouter>,
    );
    await waitFor(() => expect(screen.getByText('Test Patient')).toBeInTheDocument());

    fetchMock.mock.calls.forEach(([u, init]) => {
      const blob = `${u} ${init?.body ?? ''}`;
      expect(blob).not.toMatch(/dummy@example\.com/i);
      expect(blob).not.toMatch(/drizzle/i);
    });

    const src = fs.readFileSync(path.resolve(__dirname, 'index.jsx'), 'utf8');
    expect(src).not.toMatch(/drizzle/i);
    expect(src).not.toMatch(/dummy@example\.com/i);
  });
});
