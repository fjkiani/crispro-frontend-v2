/**
 * Legacy Gemini helper — DO NOT use for clinical EMR charting.
 * Report/quick-intake must go through backend:
 *   POST /api/tumor/quick_intake + POST /api/patients
 *
 * Browser-side GoogleGenerativeAI with VITE_GEMINI_API_KEY is forbidden.
 */
export function getGeminiModel() {
  throw new Error(
    'Browser Gemini is disabled. Use POST /api/tumor/quick_intake and EMR patient APIs instead.',
  );
}

export default { getGeminiModel };
