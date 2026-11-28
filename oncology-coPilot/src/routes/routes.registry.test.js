import { describe, it, expect } from 'vitest';
import { getAllRoutes, routeCategories } from './index';

const pathsOf = (routes) => routes.map((r) => r?.props?.path).filter(Boolean);

describe('route registry', () => {
  const all = pathsOf(getAllRoutes(false, false));

  it('registers hospital tumor-board routes in getAllRoutes()', () => {
    expect(all).toContain('/hospital/tumor-board');
    expect(all).toContain('/hospital/tumor-board/:patientId');
  });

  it('registers every hospital and pharma route in getAllRoutes()', () => {
    const hospital = pathsOf(routeCategories.hospital);
    const pharma = pathsOf(routeCategories.pharma);
    expect(hospital).toEqual(
      expect.arrayContaining(['/hospital/tumor-board', '/hospital/tumor-board/:patientId']),
    );
    expect(pharma.length).toBeGreaterThan(0);
    [...hospital, ...pharma].forEach((p) => expect(all).toContain(p));
  });

  it('exposes pharma routes under /pharma/*', () => {
    const pharma = pathsOf(routeCategories.pharma);
    expect(pharma.every((p) => p.startsWith('/pharma/'))).toBe(true);
    expect(pharma).toContain('/pharma/dashboard');
  });

  it('keeps the patient journey routes registered', () => {
    expect(all).toContain('/ayesha/journey/profile');
    expect(all).toContain('/ayesha/journey/board');
    expect(all).toContain('/ayesha/journey');
  });
});
