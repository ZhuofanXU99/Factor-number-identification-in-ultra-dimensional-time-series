"""Validated concurrent HTTP ranges with durable checkpoints; never log URLs."""
import concurrent.futures
import hashlib
import json
import os
import shutil
import threading
import time
from pathlib import Path
from urllib.parse import urlsplit

import requests


def download_ranges(url, size, target, chunk_bytes=1024 * 1024, retries=6, workers=8,
                    request_bytes=None):
    """Retry only failed byte ranges and preserve completed ranges on restart.

    Range bodies are validated against HTTP 206, Content-Range and exact byte
    count. Completed segments include their SHA256 in the filename, allowing
    restart to reject damaged segments. The caller still audits GRIB semantics
    before promoting the assembled partial file into the canonical archive.
    """
    if min(size, chunk_bytes, workers, retries) <= 0:
        raise ValueError('Nonpositive download parameter')
    request_bytes = chunk_bytes if request_bytes is None else request_bytes
    if request_bytes <= 0:
        raise ValueError('Nonpositive HTTP request size')
    target = Path(target)
    parts = target.with_name(target.name + '.parts')
    parts.mkdir(parents=True, exist_ok=True)
    location = urlsplit(url)
    # Signed query parameters may change while the underlying object is fixed.
    identity = {'object_hash': hashlib.sha256((location.netloc + location.path).encode()).hexdigest(),
                'size': size, 'chunk_bytes': chunk_bytes}
    meta = parts / 'identity.json'
    if meta.exists():
        previous = json.loads(meta.read_text())
        if (previous.get('object_hash') == identity['object_hash'] and
                previous.get('size') == size and
                isinstance(previous.get('chunk_bytes'), int) and previous['chunk_bytes'] > 0):
            # Tuning defaults must not discard segments of this same object.
            chunk_bytes = previous['chunk_bytes']
            identity['chunk_bytes'] = chunk_bytes
        else:
            shutil.rmtree(parts)
            parts.mkdir()
    meta.write_text(json.dumps(identity))
    ranges = [(i, min(i + chunk_bytes, size) - 1) for i in range(0, size, chunk_bytes)]
    ready = {}
    for p in parts.glob('*.part'):
        fields = p.name.split('.')
        try:
            offset = int(fields[0])
            body = p.read_bytes()
            valid = (offset % chunk_bytes == 0 and 0 <= offset < size and
                     len(body) == min(chunk_bytes, size - offset) and
                     hashlib.sha256(body).hexdigest() == fields[1])
        except (ValueError, IndexError, OSError):
            valid = False
        if valid:
            ready[offset] = p
        else:
            p.unlink(missing_ok=True)
    local = threading.local()
    sessions = []
    session_lock = threading.Lock()
    retry_counts = {}

    def fetch(start, end):
        if not hasattr(local, 'session'):
            local.session = requests.Session()
            with session_lock:
                sessions.append(local.session)
        # Checkpoint size may come from an earlier run. HTTP requests can be
        # smaller without discarding those validated checkpoints. Retain every
        # complete subrange in memory while retrying only its missing suffix.
        body = bytearray()
        request_size = min(request_bytes, end - start + 1)
        minimum_size = min(64 * 1024, request_size)
        failures = 0
        while len(body) < end - start + 1:
            first = start + len(body)
            last = min(end, first + request_size - 1)
            try:
                began = time.monotonic()
                with local.session.get(url, headers={'Range': f'bytes={first}-{last}',
                        'Accept-Encoding': 'identity'}, stream=True, timeout=(15, 15)) as response:
                    if response.status_code != 206:
                        raise ValueError(f'HTTP {response.status_code}')
                    if response.headers.get('Content-Range') != f'bytes {first}-{last}/{size}':
                        raise ValueError('Unexpected Content-Range')
                    piece = bytearray()
                    for block in response.iter_content(chunk_size=16 * 1024):
                        piece.extend(block)
                        if len(piece) > last - first + 1:
                            raise ValueError('Oversized range body')
                        if time.monotonic() - began > 35 and len(piece) < last - first + 1:
                            raise TimeoutError('Slow range body')
                    if len(piece) != last - first + 1:
                        raise ValueError('Truncated range body')
                body.extend(piece)
                failures = 0
            except (requests.RequestException, ValueError, TimeoutError) as exc:
                failures += 1
                with session_lock:
                    kind = type(exc).__name__
                    retry_counts[kind] = retry_counts.get(kind, 0) + 1
                if failures >= retries:
                    raise RuntimeError(f'Range offset={first} failed: {type(exc).__name__}') from None
                request_size = max(minimum_size, request_size // 2)
                time.sleep(min(10, 2 ** (failures - 1)))
        digest = hashlib.sha256(body).hexdigest()
        path = parts / f'{start}.{digest}.part'
        tmp = path.with_suffix('.tmp')
        with tmp.open('wb') as out:
            out.write(body)
            out.flush()
            os.fsync(out.fileno())
        os.replace(tmp, path)
        return start, path

    completed_bytes = sum(p.stat().st_size for p in ready.values())
    resumed_bytes = completed_bytes
    started = time.monotonic()
    last_report = 0
    progress_path = target.with_name(target.name + '.progress.json')

    def report():
        nonlocal last_report
        with session_lock:
            failures = dict(retry_counts)
        elapsed = time.monotonic() - started
        value = {'completed_bytes': completed_bytes, 'total_bytes': size,
                 'completed_ranges': len(ready), 'total_ranges': len(ranges),
                 'workers': workers, 'chunk_bytes': chunk_bytes,
                 'request_bytes': request_bytes, 'resumed_bytes': resumed_bytes,
                 'elapsed_seconds': elapsed, 'retry_counts': failures,
                 'verified_bytes_per_second': (completed_bytes-resumed_bytes)/max(elapsed, 0.001),
                 'updated_epoch': time.time()}
        tmp = progress_path.with_suffix('.tmp')
        tmp.write_text(json.dumps(value))
        os.replace(tmp, progress_path)
        print(f'RANGES {target.name} bytes={completed_bytes}/{size} elapsed={time.monotonic()-started:.0f}s', flush=True)
        last_report = time.monotonic()

    report()
    errors = []
    try:
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
            futures = {pool.submit(fetch, a, b): a for a, b in ranges if a not in ready}
            while futures:
                done, _ = concurrent.futures.wait(futures, timeout=30,
                    return_when=concurrent.futures.FIRST_COMPLETED)
                for future in done:
                    futures.pop(future)
                    try:
                        offset, path = future.result()
                        ready[offset] = path
                        completed_bytes += path.stat().st_size
                    except RuntimeError as exc:
                        errors.append(str(exc))
                if time.monotonic() - last_report >= 30:
                    report()
    finally:
        for session in sessions:
            session.close()
    report()
    if errors:
        raise RuntimeError(f'{len(errors)} ranges remain; verified segments saved for resume') from None
    with target.open('wb') as dest:
        for start, end in ranges:
            body = ready[start].read_bytes()
            if len(body) != end - start + 1 or hashlib.sha256(body).hexdigest() != ready[start].name.split('.')[1]:
                raise RuntimeError('Segment changed before assembly')
            dest.write(body)
        dest.flush()
        os.fsync(dest.fileno())
    if target.stat().st_size != size:
        raise RuntimeError('Final download size mismatch')
    shutil.rmtree(parts)


def download_result(result, target):
    if not hasattr(result, 'location'):
        result = result.get_results()
    return download_ranges(result.location, int(result.content_length), target,
        workers=int(os.environ.get('ERA5_DOWNLOAD_WORKERS', '8')),
        request_bytes=int(os.environ.get('ERA5_DOWNLOAD_REQUEST_BYTES', str(1024 * 1024))))
