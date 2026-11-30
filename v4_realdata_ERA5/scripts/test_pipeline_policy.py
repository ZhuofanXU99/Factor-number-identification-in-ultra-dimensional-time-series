"""Verify no false completion, finite retries and production season readiness."""
import json
import unittest
import pipeline_policy as policy
import run_pipeline


class PipelineTests(unittest.TestCase):
    def test_three_attempts_with_backoff(self):
        stage = {}
        for attempt in range(1,4):
            epoch = (attempt-1)*1000
            self.assertTrue(policy.can_attempt(stage,'model',epoch))
            policy.begin(stage,'model')
            self.assertFalse(policy.finish(stage,'model',1,False,epoch))
            self.assertFalse(policy.can_attempt(stage,'model',epoch+100))
            stage = json.loads(json.dumps(stage))  # persisted state / restart
        self.assertEqual(stage['status'],'FAILED_MODEL')
        self.assertFalse(policy.can_attempt(stage,'model',1e10))

    def test_exit_zero_requires_complete_artifact(self):
        stage = {}; policy.begin(stage,'model')
        self.assertFalse(policy.finish(stage,'model',0,False,10))
        self.assertEqual(stage['status'],'RETRY_MODEL')

    def test_success_stops_retry(self):
        stage = {}; policy.begin(stage,'model')
        policy.finish(stage,'model',1,False,10)
        policy.begin(stage,'model')
        self.assertTrue(policy.finish(stage,'model',0,True,1000))
        self.assertEqual(stage['status'],'COMPLETE')
        self.assertNotIn('model_next_retry_epoch',stage)

    def test_four_seasons_exact_year_and_mam_gap(self):
        seasons = [run_pipeline.needed(n) for n in ['MAM','JJA','SON','DJF']]
        self.assertEqual([len(x) for x in seasons],[2208,2208,2184,2160])
        self.assertEqual(len(set.union(*seasons)),8760)
        self.assertEqual(sum(map(len,seasons)),8760)
        self.assertIn('2026-03-31T23:00:00+00:00',seasons[0])
        self.assertNotIn('2025-06-01T00:00:00+00:00',seasons[0])
        self.assertFalse(any(t.startswith('2026-04') for t in set.union(*seasons)))
        self.assertEqual(len(run_pipeline.needed('PILOT720')),722)


if __name__ == '__main__':
    result=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(PipelineTests))
    run_pipeline.atomic(run_pipeline.ROOT/'validation/pipeline_policy_tests.json',
                        {'status':'PASS' if result.wasSuccessful() else 'FAIL','tests':result.testsRun})
    raise SystemExit(0 if result.wasSuccessful() else 1)
