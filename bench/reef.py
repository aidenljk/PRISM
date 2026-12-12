"""Reduce matched ReefBench and SceneCompare runs. See reef.md. Requires NumPy."""
import argparse
import csv
from pathlib import Path

import numpy as np


Y = np.array([.2126, .7152, .0722])
HEADER = ['technique', 'seed_a', 'seed_b', 'passes_a', 'seconds_a', 'passes_b', 'seconds_b',
          'twin_relmse', 'median', 'p99', 'mean_Y'] + [f'region_{i}' for i in range(12)]


def read(folder, method, seconds, seed, dispersion=False):
    meta = (folder / 'render.txt').read_text(encoding='utf-8')
    m = dict(s.split('=', 1) for s in meta.splitlines() if '=' in s)
    expected = dict(denoiser='NONE', gpu_used='true', cpu_used='false', strict='true', volumes='true',
                    pixel_filter='gaussian radius 1.5 (all integrators)', radiance_clamp='off',
                    resolution='480x270', dispersion='true (+water)' if dispersion else 'true')
    if method == 'ADAPTIVE':
        expected.update(merge_radius='0.05 shrinking with alpha 0.75', estimator='consistent (biased for finite samples)')
    # The archived experiment predates the seed field. Check it on new captures.
    if 'seed' in m:
        expected['seed'] = str(seed)
    for key, value in expected.items():
        if m[key] != value:
            raise ValueError(f'{folder}: expected {key}={value}, got {m[key]}')
    if (m['integrator'].split()[0] != method or m['manifold_sampling'] == 'true'
            or int(m['camera_medium'], 16) & 255 != 3
            or not seconds - .05 <= float(m['seconds']) <= seconds + 1):
        raise ValueError(f'{folder}: wrong integrator, camera medium or time budget')
    # SpectralGI beauty.exr only: uncompressed FLOAT B/G/R, scanlines in increasing y.
    path = folder / 'beauty.exr'
    raw = np.fromfile(path, offset=path.stat().st_size - 270 * (480*12+8), dtype='<f4').reshape(270, -1)
    hdr = raw.view('<i4')[:, :2]
    if not np.array_equal(hdr[:, 0], np.arange(270)) or not np.all(hdr[:, 1] == 480*12):
        raise ValueError(f'{path}: not a 480x270 FLOAT render')
    rgb = raw[:, 2:].reshape(270, 3, 480)[:, ::-1, :].transpose(0, 2, 1).astype(float)
    if not np.isfinite(rgb).all() or not rgb.mean() > 0:
        raise ValueError(f'{path}: empty image or non-finite pixel')
    count = m['gpu_samples_per_pixel' if method == 'PATH' else 'gpu_iterations']
    if int(count) < 2:
        raise ValueError(f'{folder}: insufficient samples')
    return rgb, count, m['seconds']


def means(y):
    return [y.mean(), *y.reshape(3, 90, 4, 120).mean(axis=(1, 3)).ravel()]


def twins(root, label, seeds):
    disp = label.endswith('-disp')
    folder = root / label / 'spectralgi/renders'
    (a, na, ta), (b, nb, tb) = [read(folder / f'reef-{s}', 'ADAPTIVE', 18 if disp else 22, s, disp) for s in seeds]
    y = ((a+b)*.5) @ Y
    if np.array_equal(a, b) or not y.mean() > 0:
        raise ValueError(f'{folder}: duplicate runs or nonpositive luminance')
    mse = .5 * ((a-b)**2 @ Y) / (y*y + (.02*y.mean())**2)
    return [label, *seeds, na, ta, nb, tb, mse.mean(), np.median(mse), np.percentile(mse, 99), *means(y)]


def reduce(root, noon):
    rows = []
    for suffix in ([''] if noon else ['', '-disp']):
        pairs = [(23, 2017)] if noon else [(7, 1009)] if suffix else [(7, 1009), (42, 4093)]
        arms = []
        for label in ('control', 'beam'):
            group = [twins(root, label+suffix, seeds) for seeds in pairs]
            rows.extend(group)
            arms.append(np.mean([r[7:] for r in group], axis=0))
        print('beam'+suffix, 'relative changes (%): MSE, median, p99, mean Y, 12 regions')
        print(((arms[1] / arms[0] - 1) * 100).round(2))
    if noon:
        if (root / 'legacy-beam').is_dir():
            rows.append(twins(root, 'legacy-beam', (23, 2017)))
        references, counts = [], []
        for method, seed, seconds in [('PATH', 5549, 60), ('PATH', 8513, 60),
                                      ('PATH', 16271, 120), ('BDPT', 3593, 90)]:
            folder = root / f'{method.lower()}-{seed}' / 'spectralgi/renders' / f'cmp-{method.lower()}-{seconds}'
            rgb, n, t = read(folder, method, seconds, seed)
            values = means(rgb @ Y)
            rows.append([method, seed, '', n, t, '', '', '', '', '', *values])
            if method == 'PATH':
                references.append(values)
                counts.append(int(n))
        ref = np.average(references, axis=0, weights=counts)
        print('PT pooled by sample count, mean Y and 12 regions:', ref.round(6))
        for row in rows:
            if row[2] != '':
                print(row[0], 'difference from pooled PT (%):', ((row[10:] / ref - 1) * 100).round(2))
    return rows


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('data', type=Path)
    parser.add_argument('--noon', action='store_true', help='Process the independent stairwell check instead')
    parser.add_argument('--output', type=Path, help='Write a CSV after validating all inputs')
    args = parser.parse_args()
    result = []
    for row in reduce(args.data, args.noon):
        result.append(row[:7] + [f'{v:.6f}' if v != '' else '' for v in row[7:]])
        print(*result[-1][:11])
    if args.output:
        with args.output.open('w', newline='', encoding='utf-8') as f:
            writer = csv.writer(f, lineterminator='\n')
            writer.writerow(HEADER)
            writer.writerows(result)