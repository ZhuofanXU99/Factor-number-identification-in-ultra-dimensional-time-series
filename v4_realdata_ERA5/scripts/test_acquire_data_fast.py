"""Regression checks for the download scheduling and restart contracts."""
import json
import tempfile
import unittest
from datetime import date, timedelta
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import requests
import acquire_data_fast as fast
from era5_io import atomic_json, request_for, tag, sha256


class AcquisitionTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.raw = self.root / 'data/raw'
        self.out = self.root / 'data/processed'
        self.raw.mkdir(parents=True)
        self.out.mkdir(parents=True)
        (self.root / 'logs').mkdir()

    def tearDown(self):
        self.tmp.cleanup()

    def register(self, job, submitted=True):
        key = tag(*job)
        atomic_json(self.raw / f'era5_t_{key}.request.json', request_for(*job))
        if submitted:
            atomic_json(self.raw / f'era5_t_{key}.remote.json', {'request_id': key})

    def test_preserve_submitted_requests_and_cover_exactly_395_days(self):
        jobs = [(2025, 4, [1]), (2025, 6, list(range(1, 8))),
                (2025, 6, list(range(8, 15))), (2026, 3, list(range(1, 32)))]
        for job in jobs:
            self.register(job)
        plan = fast.build_plan(self.raw)
        self.assertTrue(all(j in plan for j in jobs))
        self.assertIn((2025, 6, list(range(15, 31))), plan)
        self.assertEqual(plan[0], jobs[-1])
        dates = [date(y, m, d) for y, m, ds in plan for d in ds]
        expected = [date(2025, 4, 1) + timedelta(days=i) for i in range(395)]
        self.assertEqual(sorted(dates), expected)

    def test_reject_overlapping_submitted_blocks(self):
        self.register((2025, 6, list(range(1, 8))))
        self.register((2025, 6, list(range(1, 31))))
        with self.assertRaisesRegex(AssertionError, 'overlapping'):
            fast.build_plan(self.raw)

    def test_unsubmitted_week_does_not_prevent_month_batch(self):
        self.register((2025, 6, list(range(1, 8))), submitted=False)
        self.assertIn((2025, 6, list(range(1, 31))), fast.build_plan(self.raw))

    def test_wrong_region_is_rejected(self):
        req = request_for(2025, 6, list(range(1, 8)))
        req['area'] = [60, -80, 20, 0]
        with self.assertRaises(AssertionError):
            fast.parse_request(req)

    def test_worker_quota_is_retryable_and_id_is_durable(self):
        job = (2026, 3, list(range(1, 32)))
        quota = requests.HTTPError('Maximum number queued requests reached')
        quota.response = SimpleNamespace(status_code=403)
        remote = SimpleNamespace(request_id='test-id', json={'status': 'successful'})
        from unittest.mock import Mock
        api = Mock()
        api.get_jobs.return_value = SimpleNamespace(json={'jobs': []})
        api.submit.side_effect = [quota, remote]
        c = SimpleNamespace(client=api)
        with patch.multiple(fast, ROOT=self.root, RAW=self.raw, OUT=self.out), \
             patch.object(fast, 'client', return_value=c), \
             patch.object(fast.time, 'sleep'), \
             patch.object(fast.downloader, 'run_block'), \
             patch.object(fast.converter, 'convert', return_value={'hours': 744}):
            self.assertEqual(fast.worker(job), '20260301_31')
        self.assertEqual(api.submit.call_count, 2)
        state = json.loads((self.raw / 'era5_t_20260301_31.remote.json').read_text())
        self.assertEqual(state['request_id'], 'test-id')
        status = json.loads((self.root / 'logs/fast_20260301_31.json').read_text())
        self.assertEqual(status['status'], 'COMPLETE')
        self.assertEqual(status['failures'], 0)

    def test_delayed_quota_rejection_does_not_consume_failure_budget(self):
        from unittest.mock import Mock
        job = (2026, 3, list(range(1, 32)))
        self.register(job)
        rejected = Mock(request_id='quota-id', request=request_for(*job),
                        json={'status': 'rejected'})
        rejected.get_results.side_effect = requests.HTTPError(
            '400: Maximum number queued requests for this dataset has been reached')
        accepted = SimpleNamespace(request_id='new-id', json={'status': 'successful'})
        api = Mock()
        api.get_remote.return_value = rejected
        api.get_jobs.return_value = SimpleNamespace(json={'jobs': []})
        api.submit.return_value = accepted
        with patch.multiple(fast, ROOT=self.root, RAW=self.raw, OUT=self.out), \
             patch.object(fast, 'client', return_value=SimpleNamespace(client=api)), \
             patch.object(fast.time, 'sleep'), \
             patch.object(fast.downloader, 'run_block'), \
             patch.object(fast.converter, 'convert', return_value={'hours': 744}):
            fast.worker(job)
        status = json.loads((self.root / 'logs/fast_20260301_31.json').read_text())
        self.assertEqual(status['status'], 'COMPLETE')
        self.assertEqual(status['failures'], 0)
        self.assertEqual(status['failed_request_ids'], ['quota-id'])

    def test_worker_resumes_without_resubmitting(self):
        from unittest.mock import Mock
        job = (2026, 3, list(range(1, 32)))
        self.register(job)
        remote = SimpleNamespace(request_id='existing-id', request=request_for(*job),
                                 json={'status': 'successful'})
        api = Mock()
        api.get_remote.return_value = remote
        c = SimpleNamespace(client=api)
        with patch.multiple(fast, ROOT=self.root, RAW=self.raw, OUT=self.out), \
             patch.object(fast, 'client', return_value=c), \
             patch.object(fast.downloader, 'run_block'), \
             patch.object(fast.converter, 'convert', return_value={'hours': 744}):
            fast.worker(job)
        api.submit.assert_not_called()
        api.get_remote.assert_called_once()

    def test_corrupted_netcdf_not_counted_complete(self):
        job = (2025, 6, [1])
        raw = self.raw / 'era5_t_20250601_01.grib'
        nc = self.out / 'era5_t_20250601_01.nc'
        raw.write_bytes(b'raw')
        nc.write_bytes(b'original')
        atomic_json(nc.with_suffix('.audit.json'), {'status': 'verified', 'hours': 24,
                    'source_sha256': sha256(raw), 'output_sha256': sha256(nc)})
        with patch.multiple(fast, RAW=self.raw, OUT=self.out):
            self.assertTrue(fast.ready(job))
            nc.write_bytes(b'corrupted')
            self.assertFalse(fast.ready(job))


if __name__ == '__main__':
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(AcquisitionTests)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    atomic_json(fast.ROOT / 'validation/acquisition_acceleration_tests.json', {
        'status': 'PASS' if result.wasSuccessful() else 'FAIL',
        'tests': result.testsRun, 'failures': len(result.failures),
        'errors': len(result.errors), 'updated_utc': fast.now(),
        'scope': 'scheduling, exact coverage, quota retry, restart and corruption checks; simulated API'})
    raise SystemExit(0 if result.wasSuccessful() else 1)
