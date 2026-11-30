"""Ensure reports do not promote partial results or stale worker states."""
import json
import os
import tempfile
import unittest
from pathlib import Path
import progress_summary as summary


class SummaryTests(unittest.TestCase):
    def test_excludes_stale_workers_and_unfinished_results(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            def save(name,value):
                p=root/name;p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(value))
            save('EXPERIMENT_CONFIG.json',summary.load(summary.ROOT/'EXPERIMENT_CONFIG.json'))
            save('data/DATA_MANIFEST.json',{'status':'PARTIAL','hours':1,'expected_hours':9480,'blocks':1,
                 'files':[{'file':'era5_t_20250401_01.nc','times':['2025-04-01T00:00:00+00:00']}]})
            save('logs/acquisition_status.json',{'started_utc':'2026-10-24T00:00:00+00:00'})
            save('logs/fast_old.json',{'tag':'old','pid':os.getpid(),'status':'ACCEPTED','started_utc':'2026-10-23T00:00:00+00:00'})
            save('logs/fast_new.json',{'tag':'new','pid':os.getpid(),'status':'ACCEPTED','started_utc':'2026-10-24T01:00:00+00:00'})
            save('logs/fast_done.json',{'tag':'20250401_01','pid':os.getpid(),'status':'DOWNLOADING','started_utc':'2026-10-24T01:00:00+00:00'})
            save('results/MAM/run_manifest.json',{'status':'RUNNING','rank':7})
            csv=root/'results/MAM/reconstruction_metrics.csv'
            csv.write_text('dataset,algorithm,weighted_R2\nMAM,eof,0.99\n')
            snap=summary.collect(root)
            self.assertEqual([x['tag'] for x in snap['active_downloads']],['new'])
            self.assertEqual(snap['results'],[])
            mam=next(x for x in snap['coverage'] if x['name']=='MAM')
            self.assertEqual(mam['available'],1)
            self.assertEqual(mam['required'],2208)
            save('results/MAM/run_manifest.json',{'status':'COMPLETE','rank':7})
            snap=summary.collect(root)
            self.assertEqual(len(snap['results']),1)
            self.assertEqual(snap['results'][0]['kind'],'reconstruction')


if __name__=='__main__':
    result=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(SummaryTests))
    (summary.ROOT/'validation/progress_summary_tests.json').write_text(json.dumps(
       {'status':'PASS' if result.wasSuccessful() else 'FAIL','tests':result.testsRun,
        'checks':['unfinished model metrics excluded','old worker with reused PID excluded','verified blocks excluded from active list','MAM counts audited hours']}))
    raise SystemExit(0 if result.wasSuccessful() else 1)
