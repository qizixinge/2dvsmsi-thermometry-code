"""Independent recomputation of the bin-shift sign test (specification: tests/BINSHIFT_SPEC.md, sections 3-4).

Written from the specification, not from the MATLAB code (code/supporting_analyses/binshift_sign_test.m). It reads the
uncorrected per-bin images in data/binshift_bins_echo1.mat, recomputes for every file the slope k of the rod-end centroid
midpoint against the bin frequency and the column control slope kp, applies the decision rule, and compares the result
with the MATLAB output (binshift_results.txt and numbers_binshift.tex). The readout bandwidth is read from the [ADC]
line of the scanned sequence files.

Usage (repository root):  python tests/verify_binshift_sign.py [--results DIR]
Needs numpy and scipy (tests/requirements.txt). Prints PASS or FAIL lines; exit code 1 on any failure.
Created 2026-12-17.
"""
from pathlib import Path
import argparse
import re
import sys

import numpy as np
from scipy.io import loadmat
from scipy.stats import t as student_t

base = Path(__file__).resolve().parents[1]
ap = argparse.ArgumentParser()
ap.add_argument('--results', default=str(base / 'results'),
                help='folder with binshift_results.txt and numbers_binshift.tex (default: the reference copies in results/; '
                     'use the archived baseline here)')
ap.add_argument('--data', default=str(base / 'data' / 'binshift_bins_echo1.mat'))
args = ap.parse_args()
results = Path(args.results)

# ---- specification, section 3 (1-based image rows/columns as in the text) ----
COLS = (37, 64)
UPPER = (25, 54)
LOWER = (56, 85)
BORDER = 10          # pixels from each image edge
MULT = 3.0           # threshold = MULT x border maximum of the same bin image
MIN_PIX = 5          # pixels above threshold needed in a half-window
F_MIN_KHZ = 1.8      # only bins with |f| >= 1.8 kHz
MIN_BINS = 3         # bins with signal in both halves needed to fit a file
# ---- section 4 ----
N_SAME = 8
K_LO, K_HI = 0.26, 0.78
KP_MAX = 0.13

failures = []


def fail(msg):
    failures.append(msg)
    print('FAIL: ' + msg)


def weighted_centroid(img, rows, cols, thr):
    """Magnitude^2-weighted (row, column) centroid of the pixels above thr in a 1-based inclusive window."""
    r0, r1 = rows
    c0, c1 = cols
    sub = img[r0 - 1:r1, c0 - 1:c1]
    rr, cc = np.meshgrid(np.arange(r0, r1 + 1), np.arange(c0, c1 + 1), indexing='ij')
    keep = sub > thr
    if keep.sum() < MIN_PIX:
        return None
    w = sub[keep] ** 2
    return float((rr[keep] * w).sum() / w.sum()), float((cc[keep] * w).sum() / w.sum())


def ls_slope(x, y):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    xc = x - x.mean()
    return float((xc * (y - y.mean())).sum() / (xc ** 2).sum())


def sign_test(bins, f_khz):
    ny, nx, nbin, ntp, nvar = bins.shape
    edge = np.zeros((ny, nx), bool)
    edge[:BORDER, :] = edge[-BORDER:, :] = True
    edge[:, :BORDER] = edge[:, -BORDER:] = True
    k = np.full((ntp, nvar), np.nan)
    kp = np.full((ntp, nvar), np.nan)
    used = np.zeros((ntp, nvar), int)
    for v in range(nvar):
        for tp in range(ntp):
            fs, mid_r, mid_c = [], [], []
            for b in range(nbin):
                if abs(f_khz[b]) < F_MIN_KHZ - 1e-9:
                    continue
                img = bins[:, :, b, tp, v].astype(float)
                thr = MULT * img[edge].max()
                up = weighted_centroid(img, UPPER, COLS, thr)
                lo = weighted_centroid(img, LOWER, COLS, thr)
                if up is None or lo is None:
                    continue
                fs.append(f_khz[b])
                mid_r.append(0.5 * (up[0] + lo[0]))
                mid_c.append(0.5 * (up[1] + lo[1]))
            used[tp, v] = len(fs)
            if len(fs) >= MIN_BINS:
                k[tp, v] = ls_slope(fs, mid_r)
                kp[tp, v] = ls_slope(fs, mid_c)
    kv = k[~np.isnan(k)]
    n = kv.size
    mean = float(kv.mean())
    sd = float(kv.std(ddof=1))
    half = float(student_t.ppf(0.975, n - 1) * sd / np.sqrt(n))
    common = np.sign(mean)
    same = [int(np.sum(np.sign(k[:, v]) == common)) for v in range(nvar)]
    kp_abs = float(np.nanmean(np.abs(kp)))
    rule1 = bool(all(s >= N_SAME for s in same) and common != 0)
    rule2 = bool(K_LO <= abs(mean) <= K_HI and (mean - half > 0 or mean + half < 0))
    rule3 = bool(kp_abs < KP_MAX)
    determined = rule1 and rule2 and rule3
    s_corr = int(-common) if determined else None   # k < 0: +f content moved to smaller rows, correction s = +1
    return dict(k=k, kp=kp, used=used, n=n, mean=mean, sd=sd, lo=mean - half, hi=mean + half, same=same,
                kp_abs=kp_abs, rules=(rule1, rule2, rule3), determined=determined, s=s_corr)


def adc_bandwidth(seq):
    """Hz per pixel from the [ADC] line (id, samples, dwell ns, delay, freq, phase) of a Pulseq file."""
    sec = None
    for line in seq.read_text(encoding='utf-8').splitlines():
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        if line.startswith('['):
            sec = line
            continue
        if sec == '[ADC]':
            v = [float(x) for x in line.split()]
            return 1.0 / (v[1] * v[2] * 1e-9), v[4]
    raise ValueError(f'no [ADC] section in {seq}')


# ---- recompute ----
if not Path(args.data).is_file():
    print(f'FAIL: {args.data} not found. Fix: restore data/binshift_bins_echo1.mat from the repository.')
    sys.exit(1)
mat = loadmat(args.data)
bins = np.asarray(mat['bins'])
f_khz = np.asarray(mat['freq_hz'], float).ravel() / 1000.0
if bins.shape != (100, 100, 12, 9, 2) or f_khz.size != 12:
    fail(f'unexpected data shape {bins.shape} / {f_khz.size} frequencies. Fix: restore data/binshift_bins_echo1.mat from the release.')
    sys.exit(1)
R = sign_test(bins, f_khz)
print(f'recomputed: mean k {R["mean"]:+.6f} px/kHz, 95% interval [{R["lo"]:+.6f}, {R["hi"]:+.6f}], n {R["n"]}, '
      f'common sign PFA {R["same"][0]}/9 Full {R["same"][1]}/9, mean |kp| {R["kp_abs"]:.6f}, rules {R["rules"]}, '
      f'determined {R["determined"]}, s {R["s"]}')

bw = []
for name in ['writemy4TE1b_100_SHARE_full.seq', 'writemy4TE1b_100_SHARE_pocs06.seq']:
    seq = base / 'sequence' / name
    if seq.is_file():
        b, foff = adc_bandwidth(seq)
        bw.append(b)
        if foff != 0:
            fail(f'{name}: ADC frequency offset {foff} Hz, the analysis assumes 0. Fix: revisit the specification.')
if not bw:
    fail('no sequence file found in sequence/. Fix: run from a complete checkout.')
elif max(bw) - min(bw) > 1e-9:
    fail(f'the two sequence files have different readout bandwidths {bw}. Fix: check the sequences.')

# ---- compare with the MATLAB output ----
txt_file = results / 'binshift_results.txt'
tex_file = results / 'numbers_binshift.tex'
if not txt_file.is_file() or not tex_file.is_file():
    print(f'FAIL: {txt_file} or {tex_file} missing. Fix: restore both historical reference files from results/.')
    sys.exit(1)
txt = txt_file.read_text(encoding='utf-8')
names = {'PFA': 0, 'Full': 1}
rows = re.findall(r'^slope tp (\d) (PFA|Full)\s+k (\S+) kp (\S+) bins (\d+)', txt, re.M)
if len(rows) != 18:
    fail(f'{len(rows)} per-file slope lines in {txt_file.name}, expected 18. Fix: restore the historical reference files.')
worst_k = worst_kp = 0.0
for tp, var, ks, kps, nb in rows:
    i, v = int(tp) - 1, names[var]
    km, kpm = float(ks), float(kps)
    if np.isnan(R['k'][i, v]) != np.isnan(km):
        fail(f'tp {tp} {var}: fitted in one implementation only')
        continue
    if not np.isnan(km):
        worst_k = max(worst_k, abs(km - R['k'][i, v]))
        worst_kp = max(worst_kp, abs(kpm - R['kp'][i, v]))
    if int(nb) != R['used'][i, v]:
        fail(f'tp {tp} {var}: {nb} bins used in MATLAB, {R["used"][i, v]} here. Fix: compare the threshold and window rows/columns with the specification.')
print(f'per-file slopes: largest |MATLAB - Python| k {worst_k:.2e}, kp {worst_kp:.2e} px/kHz (limit 1e-6)')
if worst_k > 1e-6 or worst_kp > 1e-6:
    fail('per-file slopes differ by more than 1e-6 px/kHz. Fix: compare windows, threshold, weights and the fitted bins with the specification.')
m = re.search(r'mean k (\S+), SD (\S+), 95% t interval \[(\S+), (\S+)\]', txt)
if not m:
    fail('summary line "mean k ..." not found in binshift_results.txt')
else:
    got = [float(x) for x in m.groups()]
    exp = [R['mean'], R['sd'], R['lo'], R['hi']]
    d = max(abs(a - b) for a, b in zip(got, exp))
    print(f'mean, SD and 95% interval: largest difference {d:.2e} (limit 1e-6)')
    if d > 1e-6:
        fail('mean k, SD or interval differ. Fix: check the t quantile (0.975, n-1) and the sample SD (n-1).')
dm = re.search(r'^DECISION: (.*)$', txt, re.M)
if not dm:
    fail('DECISION line not found in binshift_results.txt')
else:
    if R['determined']:
        if f'correction s = {R["s"]:+d}' not in dm.group(1):
            fail(f'MATLAB decision "{dm.group(1)}" differs from the recomputed one (determined, s = {R["s"]:+d}).')
    elif 'UNDETERMINED' not in dm.group(1):
        fail(f'MATLAB decision "{dm.group(1)}" but the recomputation gives undetermined.')

mac = dict(re.findall(r'\\newcommand\{\\(n[A-Za-z]+)\}\{([^}]*)\}', tex_file.read_text(encoding='utf-8')))
bad_names = [k for k in mac if not k.startswith('nBs')]
if bad_names:
    fail(f'macros not starting with nBs: {bad_names}')
expect = {
    'nBsSignSlope': f'{R["mean"]:.3f}', 'nBsSignSlopeLo': f'{R["lo"]:.3f}', 'nBsSignSlopeHi': f'{R["hi"]:.3f}',
    'nBsSignNumFiles': f'{R["k"].size}', 'nBsSignNumFitted': f'{R["n"]}', 'nBsSignNumSame': f'{sum(R["same"])}',
    'nBsSignCtrl': f'{R["kp_abs"]:.3f}', 'nBsSignFminKhz': f'{F_MIN_KHZ:.1f}',
    'nBsSignBinsMin': f'{int(R["used"][~np.isnan(R["k"])].min())}',
    'nBsSignBinsMax': f'{int(R["used"][~np.isnan(R["k"])].max())}',
    'nBsSignNumEligible': f'{int(np.sum(np.abs(f_khz) >= F_MIN_KHZ - 1e-9))}',
}
writer = base / 'sequence' / 'writemy4TE1b_100_SHARE_full.m'
tesp = re.search(r'^\s*tesp\s*=\s*([0-9.eE+-]+)\s*;', writer.read_text(encoding='utf-8', errors='replace'), re.M) if writer.is_file() else None
if tesp:
    expect['nBsSignEchoMs'] = f'{1 * float(tesp.group(1)) * 1000:g}'   # centre echo 1 = train echo 1, TE = 1 x tesp
else:
    fail('echo spacing tesp not found in sequence/writemy4TE1b_100_SHARE_full.m. Fix: run from a complete checkout.')
if R['determined']:
    expect['nBsSignS'] = f'{R["s"]:+d}'
if bw:
    theory = 1000.0 / bw[0]
    f_max = float(np.max(np.abs(f_khz)))
    expect.update({'nBsBwPx': f'{bw[0]:.0f}', 'nBsSignTheory': f'{theory:.3f}',
                   'nBsSignPctTheory': f'{100 * abs(R["mean"]) / theory:.0f}',
                   'nBsMaxBinKhz': f'{f_max:.1f}', 'nBsMaxShiftPx': f'{f_max * theory:.1f}'})
for k, v in expect.items():
    if k not in mac:
        fail(f'macro \\{k} missing from numbers_binshift.tex. Fix: restore the historical reference files.')
    elif mac[k] != v:
        fail(f'\\{k} = {mac[k]} in numbers_binshift.tex, recomputed {v}. Fix: find which implementation departs from the specification.')
print(f'{len(expect)} macros of the sign test and the sequence constants compared')

if failures:
    print(f'FAIL: {len(failures)} problem(s); see the lines above.')
    sys.exit(1)
dec = f's = {R["s"]:+d}' if R['determined'] else 'undetermined'
print(f'PASS: sign test recomputed independently: 18 per-file slopes (max |diff| {worst_k:.1e} px/kHz), '
      f'mean/interval, decision ({dec}) and {len(expect)} macros agree with the MATLAB output')
