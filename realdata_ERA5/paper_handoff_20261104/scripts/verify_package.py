"""Check the writing package; --zip additionally builds and verifies its archive.

Dependencies: requirements.txt plus Poppler pdfinfo and pdftotext.
No raw ERA5 data, refitting, or network access is used.
"""
from pathlib import Path
import argparse
import hashlib
import json
import re
import subprocess
import zipfile
from datetime import datetime, timezone
from urllib.parse import unquote, urlsplit

import numpy as np
import pandas as pd
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
SEASONS = dict(MAM='Spring', JJA='Summer', SON='Autumn', DJF='Winter')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_json(path):
    return json.loads(path.read_text(encoding='utf-8'))


def write_json(path, obj):
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')


def included_files():
    return sorted(p for p in ROOT.rglob('*')
                  if p.is_file()
                  and '__pycache__' not in p.parts
                  and 'logs' not in p.relative_to(ROOT).parts
                  and p.suffix != '.pyc'
                  and not p.is_relative_to(ROOT/'check/visual'))


def verify():
    index = read_json(ROOT/'figure_index.json')
    captions = read_json(ROOT/'figure_captions.json')
    assert len(index) == 37 and len(captions) == 37
    assert len({e['id'] for e in index}) == 37
    assert {e['id'] for e in index} == set(captions)
    assert len(list((ROOT/'figures').glob('*.png'))) == 37
    assert len(list((ROOT/'figures').glob('*.pdf'))) == 37
    figure_checks = []
    for e in index:
        png, pdf = ROOT/e['png'], ROOT/e['pdf']
        with Image.open(png) as im:
            assert im.width > 1500 and im.height > 500, e['id']
            im.verify()
        info = subprocess.check_output(['pdfinfo', str(pdf)], text=True, encoding='utf-8')
        assert re.search(r'^Pages:\s+1\s*$', info, re.M), e['id']
        text = subprocess.check_output(['pdftotext', str(pdf), '-'], text=True, encoding='utf-8')
        assert not re.search(r'\b(?:MAM|JJA|SON|DJF)\b', text), e['id']
        if 'season_label' in e:
            assert e['season_label'] == SEASONS[e['season']]
            assert e['season_label'] in text
        elif e['kind'] != 'region':
            assert all(s in text for s in SEASONS.values()), e['id']
        if e['kind'] == 'snapshot_percent':
            assert 'Signed relative error (%)' in text, e['id']
            assert 'red: overestimate; blue: underestimate' in text, e['id']
            assert not re.search(r'\b(ratio|reconstruction percentage)\b', text, re.I)
            n = 2 if e['split'] == 'train' else 3
            assert len(re.findall(r'\b200 hPa\b', text)) == n
            assert len(re.findall(r'\b500 hPa\b', text)) == n
        figure_checks.append(dict(id=e['id'], status='PASS', pdf_pages=1,
                                  png_sha256=sha(png), pdf_sha256=sha(pdf)))

    visual = read_json(ROOT/'check/visual_review.json')
    assert visual['status'] == 'PASS'
    current_hashes = {e[k]: sha(ROOT/e[k]) for e in index for k in ['png', 'pdf']}
    assert visual['figure_sha256'] == current_hashes, (
        'Figures changed since visual review; review changed figures before packaging.')

    handoff = (ROOT/'CODEX_HANDOFF.md').read_text(encoding='utf-8')
    images = re.findall(r'!\[[^\]]*\]\(([^)]+)\)', handoff)
    assert len(images) == 37 and set(images) == {e['png'] for e in index}
    assert handoff.count('$$') > 0 and handoff.count('$$') % 2 == 0
    assert handoff.count(chr(96)*3) % 2 == 0
    for term in [r'\beta', r'\tau', r'\top', r'\frac', r'\widehat', r'\mathrm']:
        assert term in handoff, term
    link_count = 0
    generated = {'check/delivery.json', 'manifest.json'}
    for doc in [ROOT/'CODEX_HANDOFF.md', ROOT/'README.md',
                ROOT/'ER3_CENTERING_CLARIFICATION.md']:
        body = doc.read_text(encoding='utf-8')
        assert not any(ord(c) < 32 and c not in '\n\r\t' for c in body), doc.name
        assert '\ufffd' not in body
        for dest in re.findall(r'!?\[[^\]]*\]\(([^)]+)\)', body):
            if urlsplit(dest).scheme or dest.startswith('#'):
                continue
            path = unquote(dest.split('#', 1)[0])
            assert not Path(path).is_absolute(), path
            target = (doc.parent/path).resolve()
            assert target.is_relative_to(ROOT)
            assert target.is_file() or path in generated, path
            link_count += 1

    m = pd.read_csv(ROOT/'tables/matched_test_r2.csv')
    old = pd.read_csv(ROOT/'tables/forecast_24h.csv')
    daily = pd.read_csv(ROOT/'tables/daily_24h.csv')
    assert len(m) == 20 and (m.n_targets == 52).all()
    np.testing.assert_allclose(m.weighted_RMSE_K**2, m.weighted_MSE_K2, rtol=1e-12)
    np.testing.assert_allclose(m.weighted_R2,
                              1-m.weighted_MSE_K2/m.background_MSE_K2, atol=1e-12)
    for s, label in SEASONS.items():
        assert len(m[m.season == s]) == 5
        assert m[m.season == s].background_MSE_K2.nunique() == 1
        assert set(m[m.season == s].season_label) == {label}
        for a in ['cpca_ls', 'eof', 'persistence']:
            new = m[(m.season == s) & (m.algorithm == a) & (m.task == '24h')].iloc[0]
            selector = 'baseline' if a == 'persistence' else 'ER3'
            prev = old[(old.season == s) & (old.algorithm == a) &
                       (old.selector == selector)].iloc[0]
            np.testing.assert_allclose(new.weighted_RMSE_K, prev.weighted_RMSE_K, atol=1e-11)
            np.testing.assert_allclose(new.weighted_R2, prev.anomaly_R2, atol=1e-11)
            days = daily[(daily.season == s) & (daily.algorithm == a)]
            assert len(days) == 13 and set(days.day) == set(range(1, 14))
            np.testing.assert_allclose(np.sqrt(np.mean(days.RMSE**2)),
                                       new.weighted_RMSE_K, atol=1e-11)
    assert read_json(ROOT/'check/matched_r2.json')['status'] == 'PASS'
    center = read_json(ROOT/'check/er3_centering.json')
    assert center['status'] == 'PASS' and len(center['checks']) == 12
    for row in center['checks']:
        assert row['projector_formula_relative_error'] < 1e-12
        assert row['correction_identity_relative_error'] < 1e-12
    provenance = read_json(ROOT/'provenance/er3_centering_sources.json')
    for entry in provenance['files']:
        assert sha(ROOT/entry['packaged']) == entry['sha256']
    assert len(provenance['historical_checks']) >= 4
    assert all(e['status'] == 'PASS' and e['recorded_sha256'] == e['current_sha256']
               for e in provenance['historical_checks'])
    for path in (ROOT/'scripts').glob('*.py'):
        compile(path.read_text(encoding='utf-8'), str(path), 'exec')
    result = dict(
        status='PASS', checked_at_utc=datetime.now(timezone.utc).isoformat(),
        figure_pairs=37, percent_error_only_figures=16,
        seasons_displayed=list(SEASONS.values()), local_links_checked=link_count,
        markdown_images=37, csv_tables=len(list((ROOT/'tables').glob('*.csv'))),
        matched_52_target_r2_and_daily_rmse='PASS', python_syntax='PASS',
        er3_centering_algebra_and_source_hashes='PASS',
        figure_checks=figure_checks, visual_review='check/visual_review.json',
        integrity_manifest='manifest.json',
        archive_note='--zip validates CRC and every archived SHA-256; the archive '
                     'validation is stored beside the ZIP to avoid self-reference.')
    write_json(ROOT/'check/delivery.json', result)
    files = included_files()
    manifest = dict(
        algorithm='SHA-256',
        scope='All included package files except manifest.json itself.',
        files={p.relative_to(ROOT).as_posix(): sha(p)
               for p in files if p.name != 'manifest.json'})
    write_json(ROOT/'manifest.json', manifest)
    print('DELIVERY_PASS: 37 PNG/PDF pairs, 16 signed-error-only figures, '
          'season labels, relative links, metrics, and visual-review hashes.', flush=True)
    return manifest


def build_zip(manifest):
    archive = ROOT.parent/'ERA5_real_data_Codex_handoff_20261104.zip'
    temporary = archive.with_suffix('.zip.tmp')
    with zipfile.ZipFile(temporary, 'w', compression=zipfile.ZIP_DEFLATED,
                         compresslevel=6) as z:
        for path in included_files():
            z.write(path, ROOT.name+'/'+path.relative_to(ROOT).as_posix())
    expected = manifest['files'] | {'manifest.json': sha(ROOT/'manifest.json')}
    with zipfile.ZipFile(temporary) as z:
        assert z.testzip() is None
        assert set(z.namelist()) == {ROOT.name+'/'+p for p in expected}
        for path, digest in expected.items():
            assert hashlib.sha256(z.read(ROOT.name+'/'+path)).hexdigest() == digest, path
    temporary.replace(archive)
    report = dict(status='PASS', archive=archive.name, bytes=archive.stat().st_size,
                  sha256=sha(archive), included_files=len(expected), zip_crc='PASS',
                  all_archived_sha256='PASS')
    write_json(archive.with_suffix('.verification.json'), report)
    archive.with_suffix('.zip.sha256').write_text(
        report['sha256']+'  '+archive.name+'\n', encoding='utf-8')
    print(json.dumps(report, ensure_ascii=False, indent=2), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--zip', action='store_true', help='Build and verify the ZIP.')
    args = parser.parse_args()
    manifest = verify()
    if args.zip:
        build_zip(manifest)
