"""Paired slope-variation test for every radius-1 combination of ROI windows (main analysis, no displacement correction).

For each of the 9^4 = 6,561 combinations of one 3x3 window per ROI (each window kept or moved by up to one voxel per
axis; the set of Table S5/"ROI neighborhood"), the paired cluster-bootstrap test of tests/PAIRED_TESTS_SPEC.md
(T2: between-ROI CV of the MIP slopes minus that of the SOS slopes, same archived draws, same P definition) is repeated.
Nothing is selected with the result: all combinations are counted.

Inputs : data/T2MAP_and_img4i_native100.mat, data/ROI_and_tempr_resolved.mat, and from output/results/uncorrected/ (written by
         paper_results.m) statistics_results_final.mat and paired_tests_results.txt
Outputs: numbers_nbr_tests.tex and nbr_paired_tests_results.txt in output/results/uncorrected/
Run    : python code/supporting_analyses/nbr_paired_tests.py      (Python 3.12 with numpy, scipy and h5py; about half a minute)

Checks (the script stops if one fails):
  C1 the 72 per-window slopes of each variant equal the archived NBR.slope (|diff| < 1e-9);
  C2 the unshifted combination reproduces the archived paired test: CV difference (|diff| < 1e-9 against NBR.cv0),
     number of valid draws and the counts of draws <= 0 and >= 0 in paired_tests_results.txt;
  C3 the share of combinations with SOS CV below MIP CV equals the archived NBR.sos_lt_mip (|diff| < 1e-9).
"""
import os
import re
import sys
from pathlib import Path

import numpy as np
import scipy.io as sio

root = Path(__file__).resolve().parents[2]
out_dir = Path(os.getenv('VSMSI_OUTPUT_DIR') or root / 'output') / 'results' / 'uncorrected'
OFFS = (-1, 0, 1)
BATCH = 250


def stop(msg):
    sys.exit('nbr_paired_tests: ' + msg)


def load_maps(path):
    """MIP and SOS apparent-T2 maps (rows, columns, time points, variants); the file is MATLAB v7.3 (HDF5) or older."""
    try:
        m = sio.loadmat(path, variable_names=['T2MAP', 'T2MAPsos'])
        return np.asarray(m['T2MAP'], float), np.asarray(m['T2MAPsos'], float)
    except NotImplementedError:
        import h5py
        with h5py.File(path, 'r') as f:
            return np.array(f['T2MAP'], float).transpose(), np.array(f['T2MAPsos'], float).transpose()


def window_series(volume, centre):
    """ROI-mean apparent T2 of the nine windows around a 1-based centre: array (9 windows, time points)."""
    rows = []
    for dr in OFFS:
        for dc in OFFS:
            r, c = int(centre[0]) + dr, int(centre[1]) + dc
            rows.append(volume[r - 2:r + 1, c - 2:c + 1, :].reshape(9, -1).mean(axis=0))
    return np.array(rows)


def slopes(y, temp, ix=None):
    """Least-squares slopes of y (windows, time points) on temp (time points,), for each column of ix (time points, draws)."""
    if ix is None:
        ix = np.arange(temp.size)[:, None]
    t = temp[ix]
    dt = t - t.mean(axis=0)
    return np.einsum('tb,wtb->wb', dt, y[:, ix]) / (dt * dt).sum(axis=0)


def cv_all(s):
    """Between-ROI CV (%) for all combinations; s = four arrays (9, draws) -> (9, 9, 9, 9, draws)."""
    a, b, c, d = s[0][:, None, None, None], s[1][None, :, None, None], s[2][None, None, :, None], s[3][None, None, None, :]
    m = (a + b + c + d) / 4.0
    ss = a * a + b * b + c * c + d * d
    return 100.0 * np.sqrt(np.maximum(ss - 4.0 * m * m, 0.0) / 3.0) / np.abs(m)


def main():
    mip, sos = load_maps(root / 'data' / 'T2MAP_and_img4i_native100.mat')
    roi = sio.loadmat(root / 'data' / 'ROI_and_tempr_resolved.mat', squeeze_me=True)
    arch = sio.loadmat(out_dir / 'statistics_results_final.mat', squeeze_me=True, struct_as_record=False)
    nbr = arch['NBR']
    draws = np.asarray(arch['bootstrap_indices']).astype(int) - 1
    archived_test = {m.group(1): tuple(int(x) for x in m.group(2, 3, 4)) for m in re.finditer(
        r'T2 (PFA|Full)\s+CV MIP.*?\((\d+) valid draws; (\d+) <= 0, (\d+) >= 0\)',
        (out_dir / 'paired_tests_results.txt').read_text(encoding='utf8'))}
    if set(archived_test) != {'PFA', 'Full'}:
        stop('could not read the two T2 lines of paired_tests_results.txt. Fix: rerun code/supporting_analyses/paired_bootstrap_tests.m.')
    base = np.asarray(roi['ROI_2DVSMSI_100'], float)
    # analysis_geometry.m: PFA indices are the archived ones plus one column; Full indices are unchanged.
    cfg = {'PFA': (0, base + [0, 1], np.asarray(roi['temp1'], float), 1, 3, 0),
           'Full': (2, base, np.asarray(roi['temp3'], float), 2, 4, 1)}
    lines, macros = [], []
    for name, (layer, centres, temp, row_sos, row_mip, col) in cfg.items():
        ys = [window_series(sos[:, :, :, layer], centres[k]) for k in range(4)]
        ym = [window_series(mip[:, :, :, layer], centres[k]) for k in range(4)]
        for k in range(4):
            for y, row in ((ys, row_sos), (ym, row_mip)):
                dev = np.abs(slopes(y[k], temp[:, k])[:, 0].reshape(3, 3) - np.asarray(nbr.slope)[row, k, 1:4, 1:4]).max()
                if not dev < 1e-9:
                    stop('C1 failed for %s ROI %d (max deviation %.3g). Fix: check the ROI centres against code/analysis_geometry.m.' % (name, k + 1, dev))
        d0 = (cv_all([slopes(ym[k], temp[:, k]) for k in range(4)]) - cv_all([slopes(ys[k], temp[:, k]) for k in range(4)]))[..., 0]
        le = np.zeros(d0.shape, np.int64)
        ge = np.zeros(d0.shape, np.int64)
        valid = 0
        for start in range(0, draws.shape[1], BATCH):
            ix = draws[:, start:start + BATCH]
            ok = np.all(np.std(temp[ix, :], axis=0, ddof=1) >= 1e-6, axis=1)      # rule of the paired-test specification
            ix = ix[:, ok]
            valid += int(ok.sum())
            d = cv_all([slopes(ym[k], temp[:, k], ix) for k in range(4)]) - cv_all([slopes(ys[k], temp[:, k], ix) for k in range(4)])
            le += (d <= 0).sum(axis=-1)
            ge += (d >= 0).sum(axis=-1)
        p = np.minimum(1.0, 2.0 * np.minimum((le + 1) / (valid + 1), (ge + 1) / (valid + 1)))
        centre = (4, 4, 4, 4)                                                       # unshifted window of every ROI
        cv0 = np.asarray(nbr.cv0, float)
        if not abs(d0[centre] - (cv0[row_mip - 1] - cv0[row_sos - 1])) < 1e-9 or (valid, int(le[centre]), int(ge[centre])) != archived_test[name]:
            stop('C2 failed for %s: unshifted combination gives difference %.6f, %d valid draws, %d <= 0, %d >= 0. '
                 'Fix: check that statistics_results_final.mat and paired_tests_results.txt come from the same run of paper_results.m.'
                 % (name, d0[centre], valid, le[centre], ge[centre]))
        n = d0.size
        lower = int((d0 > 0).sum())
        if n != int(nbr.n_comb) or not abs(100.0 * lower / n - float(np.asarray(nbr.sos_lt_mip)[col])) < 1e-9:
            stop('C3 failed for %s: %d of %d combinations have SOS CV below MIP CV. Fix: check the window set against roi_neighbourhood().' % (name, lower, n))
        sig = int(((d0 > 0) & (p < 0.05)).sum())
        rev = int(((d0 < 0) & (p < 0.05)).sum())
        lines.append('%-4s %d combinations, %d valid draws: SOS CV below MIP CV in %d (%.2f%%); of all combinations, below with P < 0.05 in %d (%.2f%%), '
                     'above with P < 0.05 in %d; unshifted combination: difference %.2f points, P = %.5f'
                     % (name, n, valid, lower, 100.0 * lower / n, sig, 100.0 * sig / n, rev, d0[centre], p[centre]))
        macros += [('NbrTestSig' + name, '%.0f' % (100.0 * sig / n)), ('NbrTestSigNum' + name, '%d' % sig), ('NbrTestRev' + name, '%d' % rev)]
    text = 'Paired CV test (MIP minus SOS) for every radius-1 combination of ROI windows; archived draws, two-sided\n' + '\n'.join(lines) + '\nC1-C3 passed.\n'
    (out_dir / 'nbr_paired_tests_results.txt').write_text(text, encoding='utf8', newline='\n')
    head = ('% GENERATED by code/supporting_analyses/nbr_paired_tests.py; do not edit.\n'
            '% NbrTestSig: percentage of the radius-1 combinations with SOS CV below MIP CV and P < 0.05; NbrTestSigNum: their number;\n'
            '% NbrTestRev: number of combinations with SOS CV above MIP CV and P < 0.05.\n')
    (out_dir / 'numbers_nbr_tests.tex').write_text(head + ''.join('\\newcommand{\\n%s}{%s}\n' % m for m in macros), encoding='utf8', newline='\n')
    print(text, end='')


if __name__ == '__main__':
    main()
