"""Use a local HTTP server to test real ranged I/O, retries, and resume."""
import hashlib
import json
import tempfile
import threading
import unittest
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from unittest.mock import patch
import range_download as dl

DATA = bytes(range(251)) * 80


class RangeTests(unittest.TestCase):
    def test_small_http_ranges_preserve_valid_prefix_on_retry(self):
        data = bytes(range(251)) * 800
        seen = []
        bad = {65536}
        class Handler(BaseHTTPRequestHandler):
            def log_message(self, *args):
                pass
            def do_GET(self):
                a, b = map(int, self.headers['Range'][6:].split('-'))
                seen.append((a, b))
                if a in bad:
                    bad.remove(a)
                    self.send_response(503)
                    self.send_header('Content-Length', '0')
                    self.end_headers()
                    return
                self.send_response(206)
                self.send_header('Content-Range', f'bytes {a}-{b}/{len(data)}')
                self.send_header('Content-Length', str(b-a+1))
                self.end_headers()
                self.wfile.write(data[a:b+1])
        server = ThreadingHTTPServer(('127.0.0.1', 0), Handler)
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        try:
            with tempfile.TemporaryDirectory() as tmp, patch.object(dl.time, 'sleep'):
                target = Path(tmp) / 'field.partial'
                dl.download_ranges(f'http://127.0.0.1:{server.server_port}/data', len(data), target,
                                   chunk_bytes=131072, request_bytes=65536, retries=2, workers=1)
                self.assertEqual(target.read_bytes(), data)
                self.assertEqual(sum(a == 0 for a, b in seen), 1)
                self.assertEqual(sum(a == 65536 for a, b in seen), 2)
                self.assertTrue(all(b-a+1 <= 65536 for a, b in seen))
                progress = json.loads(target.with_name(target.name + '.progress.json').read_text())
                self.assertEqual(progress['retry_counts'], {'ValueError': 1})
                self.assertEqual(progress['chunk_bytes'], 131072)
        finally:
            server.shutdown()
            server.server_close()
            thread.join()

    def test_failed_large_request_falls_back_to_smaller_ranges(self):
        data = bytes(range(251)) * 800
        seen = []
        class Handler(BaseHTTPRequestHandler):
            def log_message(self, *args):
                pass
            def do_GET(self):
                a, b = map(int, self.headers['Range'][6:].split('-'))
                seen.append((a, b))
                if b-a+1 > 65536:
                    self.send_response(503)
                    self.send_header('Content-Length', '0')
                    self.end_headers()
                    return
                self.send_response(206)
                self.send_header('Content-Range', f'bytes {a}-{b}/{len(data)}')
                self.send_header('Content-Length', str(b-a+1))
                self.end_headers()
                self.wfile.write(data[a:b+1])
        server = ThreadingHTTPServer(('127.0.0.1', 0), Handler)
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        try:
            with tempfile.TemporaryDirectory() as tmp, patch.object(dl.time, 'sleep'):
                target = Path(tmp) / 'field.partial'
                dl.download_ranges(f'http://127.0.0.1:{server.server_port}/data', len(data), target,
                                   chunk_bytes=131072, retries=3, workers=1)
                self.assertEqual(target.read_bytes(), data)
                self.assertEqual(seen[:3], [(0, 131071), (0, 65535), (65536, 131071)])
        finally:
            server.shutdown()
            server.server_close()
            thread.join()

    def test_validated_retry_and_corruption_resume(self):
        seen = []
        bad = {4096}
        class Handler(BaseHTTPRequestHandler):
            def log_message(self, *args):
                pass
            def do_GET(self):
                a, b = map(int, self.headers['Range'][6:].split('-'))
                seen.append(a)
                if a in bad:
                    self.send_response(206)
                    self.send_header('Content-Range', f'bytes {a+1}-{b}/{len(DATA)}')
                else:
                    self.send_response(206)
                    self.send_header('Content-Range', f'bytes {a}-{b}/{len(DATA)}')
                self.send_header('Content-Length', str(b-a+1))
                self.end_headers()
                self.wfile.write(DATA[a:b+1])
        server = ThreadingHTTPServer(('127.0.0.1', 0), Handler)
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        try:
            with tempfile.TemporaryDirectory() as tmp:
                target = Path(tmp) / 'field.partial'
                url = f'http://127.0.0.1:{server.server_port}/data?token=one'
                with self.assertRaises(RuntimeError):
                    dl.download_ranges(url, len(DATA), target, chunk_bytes=4096, retries=1, workers=3)
                self.assertFalse(target.exists())
                parts = target.with_name(target.name + '.parts')
                preserved = list(parts.glob('*.part'))
                self.assertEqual(len(preserved), 4)
                corrupt = next(p for p in preserved if p.name.startswith('0.'))
                corrupt.write_bytes(b'corrupted')
                seen.clear()
                bad.clear()
                dl.download_ranges(url.replace('token=one','token=two'), len(DATA), target,
                                   chunk_bytes=16384, request_bytes=1024, retries=1, workers=3)
                self.assertEqual(target.read_bytes(), DATA)
                self.assertCountEqual(seen, list(range(0, 8192, 1024)))
                progress = json.loads(target.with_name(target.name + '.progress.json').read_text())
                self.assertEqual(progress['chunk_bytes'], 4096)
                self.assertFalse(parts.exists())
        finally:
            server.shutdown()
            server.server_close()
            thread.join()


if __name__ == '__main__':
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(RangeTests)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    Path(__file__).resolve().parents[1].joinpath('validation/range_download_tests.json').write_text(
        json.dumps({'status': 'PASS' if result.wasSuccessful() else 'FAIL', 'tests': result.testsRun,
                    'checks': ['real HTTP ranges','incorrect Content-Range rejected','restart skips verified ranges',
                               'corrupt saved segment redownloaded','signed query renewal','exact final bytes',
                               'smaller HTTP ranges reuse existing checkpoints',
                               'validated prefix retained after transient failure',
                               'failed large requests shrink to 64 KiB']}))
    raise SystemExit(0 if result.wasSuccessful() else 1)
