/**
 * Route Aggregator - Central route configuration
 *
 * Imports all route modules and exports them for use in App.jsx.
 * hospitalRoutes + pharmaRoutes are registered so Render deploys of
 * oncology-coPilot/ expose /hospital/* and /pharma/*.
 */

import { authRoutes } from './authRoutes';
import { coreRoutes } from './coreRoutes';
import { moatRoutes } from './moatRoutes';
import { patientRoutes } from './patientRoutes';
import { oncologistRoutes } from './oncologistRoutes';
import { hospitalRoutes } from './hospitalRoutes';
import { pharmaRoutes } from './pharmaRoutes';
import { researchRoutes } from './researchRoutes';
import { legacyRoutes } from './legacyRoutes';
import { devRoutes } from './devRoutes';
import { getExperimentalRoutes } from './experimentalRoutes';

/**
 * @param {boolean} includeDev
 * @param {boolean} includeExperimental
 */
export const getAllRoutes = (
  includeDev = import.meta.env.DEV,
  includeExperimental = import.meta.env.DEV,
) => {
  const routes = [
    ...authRoutes,
    ...coreRoutes,
    ...moatRoutes,
    ...patientRoutes,
    ...oncologistRoutes,
    ...hospitalRoutes,
    ...pharmaRoutes,
    ...researchRoutes,
    ...legacyRoutes,
  ];

  if (includeExperimental) {
    routes.push(...getExperimentalRoutes());
  }

  if (includeDev) {
    routes.push(...devRoutes);
  }

  return routes;
};

export const allRoutes = getAllRoutes();

export const routeCategories = {
  auth: authRoutes,
  core: coreRoutes,
  moat: moatRoutes,
  patient: patientRoutes,
  oncologist: oncologistRoutes,
  hospital: hospitalRoutes,
  pharma: pharmaRoutes,
  research: researchRoutes,
  legacy: legacyRoutes,
  experimental: getExperimentalRoutes,
  dev: devRoutes,
};

export default allRoutes;
