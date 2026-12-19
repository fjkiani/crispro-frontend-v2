/**
 * Shared tests list for /ayesha/tests and /ayesha/journey/tests (S44).
 */
import { useMemo } from 'react';
import { UNLOCK_TESTS, mergeTestStatus } from '../../constants/journeyPhases';
import { useAyeshaProfile } from './useAyeshaProfile';
import { useAyeshaTherapyFitBundle } from '../useAyeshaTherapyFitBundle';

export function useJourneyTestsList() {
  const { profile } = useAyeshaProfile();
  const bundleQ = useAyeshaTherapyFitBundle({ level: 'l1' });

  const completenessFromBundle = useMemo(() => {
    const l1 = bundleQ.data?.levels?.L1 || bundleQ.data?.levels?.l1 || {};
    return l1.completeness || null;
  }, [bundleQ.data]);

  const completeness = useMemo(() => {
    if (profile?.completeness) return profile.completeness;
    if (completenessFromBundle) {
      return {
        present: completenessFromBundle.present || [],
        missing: completenessFromBundle.missing || [],
        level: completenessFromBundle.level,
        completeness_score: completenessFromBundle.completeness_score,
        confidence_cap: completenessFromBundle.confidence_cap,
      };
    }
    return { present: [], missing: [] };
  }, [profile?.completeness, completenessFromBundle]);

  const mergedTests = useMemo(
    () => mergeTestStatus(UNLOCK_TESTS, completeness),
    [completeness],
  );

  return {
    mergedTests,
    completeness,
    bundle: bundleQ.data,
    isLoading: bundleQ.isLoading,
    isFetching: bundleQ.isFetching,
    error: bundleQ.error,
  };
}