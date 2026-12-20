/// <reference types="vitest" />
import { defineConfig, mergeConfig } from 'vitest/config';
import viteConfig from './vite.config.js';

// v0.4.0-alpha PLAN §3 FE-PR-A:
// The prior vitest.config.ts was empty (2 bytes) which caused Vite to error
// out with "config must export or return an object". Renaming it uncovered
// that the `"vitest"` block in package.json was not being consumed (Vitest
// only auto-picks it up with dedicated tooling). This config restores a
// working test env: jsdom + globals + jest-dom matcher setup file.
export default mergeConfig(
  viteConfig,
  defineConfig({
    test: {
      environment: 'jsdom',
      globals: true,
      setupFiles: ['./src/setupTests.js'],
      include: ['src/**/*.{test,spec}.{js,jsx,ts,tsx}'],
      exclude: [
        '**/node_modules/**',
        '**/dist/**',
        '**/_archive/**',
        '**/e2e/**',
        '**/oncology-backend-minimal/**',
      ],
      css: false,
    },
  }),
);
