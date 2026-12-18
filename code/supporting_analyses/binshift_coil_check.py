"""Reproduce T3 and audit B1-B5 from the 18 VD files and binshift_bins_echo1.mat."""
import argparse
import os
from pathlib import Path
import struct
import sys
import time

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
import scipy
from scipy import fft, io

# Fixed protocol. Spatial indices are zero-based, echo numbers are one-based.
N, COILS = 100, 20
HZ = np.array([-900, -2700, -4500, 4500, 2700, 900, -1800, -3600, -5400, 3600, 0, 1800])
MIN_HZ, THEORY = 1800, 0.520
BANDS = sorted(f for f in HZ.tolist() if abs(f) >= MIN_HZ)
CENTER, SCALE, DEGREE = 50, 20, 3
R, C = np.indices((N, N))
ROWS = (28 <= R) & (R <= 77)
SIDE = (33 <= C) & (C <= 67) & (abs(C - CENTER) > 5)
STRIP = abs(C - CENTER) <= 4
TRAIN_MIN, TEST_MIN, ZERO_MIN = 4e-6, 0.45e-6, 4e-6
POWER = 2
WINDOW = np.hamming(N + 1)[:-1]
GRID = -np.arange(-5, 5.001, 0.1)  # First maximum wins in descending displacement order.
POCS_ITERS, PHASE_WINDOW, BLEND = 30, np.hanning(23)[1:-1], np.hanning(15)[8:-1]
VARIANTS = {
    "repository": dict(source="repository"),
    "degree2": dict(degree=2), "degree4": dict(degree=4),
    "half": dict(threshold=TEST_MIN * 0.5), "double": dict(threshold=TEST_MIN * 2),
    "echo2": dict(source="echo2"), "swap": dict(swap=True),
}
LIMIT = 1e-6
CASES = {2: (1.6, 2.4), -2: (-2.4, -1.6), 0: (-0.3, 0.3)}


def check(records):
    """Apply the frozen checks only after all measurements. Never supply references to the fit."""
    # T3 printed values from the original report, columns MID through origin slope.
    reference = """570 193 0.975853 0.975415 0.973473 -0.4497
572 200 0.963314 0.962941 0.961087 -0.4648
576 194 0.976474 0.976124 0.974267 -0.4205
578 204 0.963797 0.963481 0.961681 -0.4200
582 195 0.977021 0.976604 0.974678 -0.4572
584 204 0.964940 0.964577 0.962735 -0.4602
588 196 0.977325 0.976992 0.975152 -0.4187
590 205 0.965465 0.965016 0.963075 -0.4770
594 196 0.977677 0.977356 0.975520 -0.4130
596 207 0.966311 0.965973 0.964145 -0.4452
600 197 0.978289 0.977945 0.976088 -0.4091
602 206 0.966514 0.966108 0.964209 -0.4687
606 197 0.978347 0.978045 0.976229 -0.4005
608 207 0.966603 0.966188 0.964275 -0.4583
612 196 0.979242 0.978888 0.977016 -0.4351
614 210 0.967905 0.967597 0.965793 -0.4191
618 197 0.979031 0.978644 0.976741 -0.4444
620 211 0.967566 0.967217 0.965369 -0.4302
"""
    expected = {int(s.split()[0]): s for s in reference.splitlines()}
    if len(records) != 18 or set(records) != set(expected):
        raise ValueError("Check the 18 input MIDs against the T3 acquisition list.")
    failures = []
    for mid, item in records.items():
        a = item["main"]
        line = (f"{mid} {a['test']} {a['minus']:.6f} {a['zero']:.6f} "
                f"{a['plus']:.6f} {a['slope']:.4f}")
        if line != expected[mid]:
            failures.append(f"B1 {line} vs {expected[mid]}")
        errors = np.asarray(item["errors"])
        if errors.shape != (12,) or not np.all(np.isfinite(errors) & (errors <= LIMIT)):
            failures.append(f"B2 {mid} check bin mapping and reconstruction: {errors}")
        for target, (lo, hi) in CASES.items():
            lag, estimate, count = item["synthetic"][target]
            if lag != target or not lo <= estimate <= hi or count == 0:
                failures.append(f"B3 {mid} target={target} lag={lag} estimate={estimate}")
        for name in ("main", "A", "B", *VARIANTS, "column"):
            row = item[name]
            if list(row["counts"]) != BANDS or sum(row["counts"].values()) != row["test"]:
                raise ValueError(f"Check frequency coverage for {mid} {name}.")
            if name != "swap" and not np.isfinite(row["slope"]):
                raise ValueError(f"Inspect the mask and fit for {mid} {name}.")
        if a["counts"] != item["column"]["counts"] or a["train"] != 1200:
            raise ValueError(f"Check the T3 training or column-control mask for {mid}.")
    return failures


def load_raw(path):
    """Read the final measurement only. Reject unexpected line flags or channel order."""
    with path.open("rb") as stream:
        magic, count = struct.unpack("<II", stream.read(8))
        if magic or not 1 <= count <= 64:
            raise ValueError(f"Expected a VD RAID directory in {path.name}.")
        stream.seek(8 + (count - 1) * 152)
        mid, _, offset, size, _, seq = struct.unpack("<IIQQ64s64s", stream.read(152))
        stream.seek(offset)
        header, = struct.unpack("<I", stream.read(4))
        stream.seek(offset + header)
        buf = stream.read(size - header)
    length = 16832
    nline = 0
    while not struct.unpack_from("<Q", buf, nline * length + 40)[0] & 1:
        if struct.unpack_from("<I", buf, nline * length)[0] != length:
            raise ValueError(f"Check VD record length in {path.name}.")
        nline += 1
    shots, rem = divmod(nline, 12 * 13)
    if (rem or shots not in (6, 10) or seq.rstrip(b"\0") != b"pulseq"
            or mid != int(path.name[8:13])):
        raise ValueError(f"Check the final measurement and filename in {path.name}.")
    records = np.frombuffer(buf, np.uint8, nline * length).reshape(nline, length)
    h = records[:, :192].view("<u2")
    u = records[:, :192].view("<u4")
    ch = records[:, 192:].reshape(nline, COILS, 832)
    channel_ids = ch[:, :, 24:26].view("<u2")
    if not (np.all(u[:, 1] == mid) and np.array_equal(u[:, 2], np.arange(1, nline + 1))
            and np.all(h[:, 24:26] == [N, COILS]) and np.array_equal(h[:, 26], np.arange(nline))
            and not h[:, 27:40].any() and np.all(h[:, 42] == CENTER)
            and not u[:, 11].any() and np.all(u[1:-1, 10] == 0x408)
            and u[0, 10] == 0x10000408 and u[-1, 10] == 0x20000D08
            and np.all(channel_ids == channel_ids[:1]) and np.unique(channel_ids).size == COILS):
        raise ValueError(f"Check scan counters, flags and channel order in {path.name}.")
    return mid, ch[:, :, 32:].view("<c8").reshape(shots, 12, 13, COILS, N)


def encoding(shots):
    """Return the ten phase encodes per shot, central echo first."""
    if shots == 10:
        return np.array([np.r_[-5:0, 0:5] + np.repeat([-5*i, 5*i], 5)
                         for i in range(10)]).T
    pe = np.roll(np.arange(-10, 50), -1).reshape(10, 6)
    pe = np.roll(pe, -(np.argmin(abs(pe)) // 6), axis=0)
    pe[1:] = np.roll(pe[1:], 1, axis=0)
    pe[2:, -1] = np.roll(pe[2:, -1], 1)
    return pe.T


def kspace(raw, band, echo):
    k = np.zeros((COILS, N, N), complex)
    k.transpose(2, 0, 1)[CENTER + encoding(len(raw))] = raw[:, band][:, np.r_[echo-1, 4:13]]
    return k


def transform(x, inverse=True):
    op = fft.ifft2 if inverse else fft.fft2
    axes = (-2, -1)
    return fft.fftshift(op(fft.ifftshift(x, axes=axes)), axes=axes)


def pocs(k):
    """Partial Fourier completion by projections onto convex sets, as in the repository path."""
    a = k[:, :, ::-1]
    g = np.zeros(N)
    g[39:60] = PHASE_WINDOW
    phase = np.exp(1j * np.angle(transform(a * g * WINDOW[:, None])))
    z = abs(transform(a)) * phase
    for _ in range(POCS_ITERS):
        v = transform(z, inverse=False)
        v[:, :, :60] = a[:, :, :60]
        z = abs(transform(v)) * phase
    v = transform(z, inverse=False)
    v[:, :, :54] = a[:, :, :54]
    v[:, :, 54:60] = a[:, :, 54:60] * BLEND + v[:, :, 54:60] * (1 - BLEND)
    return transform(v[:, :, ::-1])


def windowed(k):
    return transform(k * WINDOW * WINDOW[:, None])


def basis(r, c, degree):
    y, x = (r - CENTER) / SCALE, (c - CENTER) / SCALE
    return np.stack([y**i * x**(j-i) for j in range(degree+1) for i in range(j+1)], axis=-1)


def fit_model(image, mask, degree):
    z = image[:, mask]
    u = z / np.linalg.norm(z, axis=0)
    p = np.einsum("in,jn->nij", u, u.conj())
    design = basis(R[mask], C[mask], degree)
    rank = np.linalg.matrix_rank(design) if len(design) else 0
    if rank < design.shape[1]:
        return None, rank
    coef = np.linalg.pinv(design) @ p.reshape(len(design), -1)
    return coef.reshape(-1, COILS, COILS), rank


def matcher(coef, degree, r, c, z, column=False):
    """Evaluate fitted-matrix cosines without forming a matrix at each trial location."""
    u = z / np.linalg.norm(z, axis=0)
    h = np.einsum("in,kij,jn->nk", u.conj(), coef, u, optimize=True).real
    flat = coef.reshape(len(coef), -1)
    gram = (flat @ flat.conj().T).real

    def score(d):
        x = basis(r[:, None] - d * (not column), c[:, None] - d * column, degree)
        return (h[:, None, :] * x).sum(-1) / np.sqrt(((x @ gram) * x).sum(-1))

    return score


def locate(score):
    scores = score(GRID)
    if not np.isfinite(scores).all():
        raise ValueError("Inspect signal normalization and the fitted matrix norm.")
    return GRID[scores.argmax(axis=1)]


def origin_slope(f, d, weight):
    return np.sum(weight * f * d) / np.sum(weight * f**2)


def evaluate(images, degree=DEGREE, threshold=TEST_MIN, swap=False, end=None, column=False):
    rows = ROWS.copy()
    if end is not None:
        rows &= R < CENTER if end == "A" else R >= CENTER
    train = rows & (STRIP if swap else SIDE) & (np.linalg.norm(images[0], axis=0) > TRAIN_MIN)
    region = rows & (SIDE if swap else STRIP)
    coef, rank = fit_model(images[0], train, degree)
    counts, points = {}, []
    for hz in BANDS:
        z = images[hz]
        mag = np.linalg.norm(z, axis=0)
        mask = region & (mag > threshold)
        counts[hz] = int(mask.sum())
        if not counts[hz] or coef is None:
            continue
        score = matcher(coef, degree, R[mask], C[mask], z[:, mask], column)
        d = locate(score)
        f = hz / 1000
        s = score(np.array([-THEORY, 0., THEORY]) * f)
        points.append(np.column_stack((np.full_like(d, f), mag[mask]**POWER, d, s)))
    row = dict(train=int(train.sum()), rank=int(rank), test=sum(counts.values()), counts=counts,
               minus=np.nan, zero=np.nan, plus=np.nan, slope=np.nan)
    if points:
        q = np.concatenate(points)
        f, weight, d = q[:, :3].T
        row["minus"], row["zero"], row["plus"] = np.average(q[:, 3:], axis=0, weights=weight)
        row["slope"] = origin_slope(f, d, weight)
        for key, ix in (("pos", f > 0), ("neg", f < 0)):
            if ix.any():
                row[key] = origin_slope(f[ix], d[ix], weight[ix])
                row[key + "_leverage"] = np.sum(weight[ix] * f[ix]**2) / np.sum(weight * f**2)
    return row


def estimate_control(coef, image):
    """Blind control: no frequency, target, lag or unshifted image as input."""
    mag = np.linalg.norm(image, axis=0)
    mask = ROWS & STRIP & (mag > ZERO_MIN)
    score = matcher(coef, DEGREE, R[mask], C[mask], image[:, mask])
    return np.average(locate(score), weights=mag[mask]**POWER), int(mask.sum())


def controls(k):
    base = windowed(k)
    mag = np.linalg.norm(base, axis=0)
    coef, _ = fit_model(base, ROWS & SIDE & (mag > TRAIN_MIN), DEGREE)
    out = {}
    for shift in CASES:
        ramp = np.exp(-2j * np.pi * shift * (np.arange(N) - (N-1)/2) / N)
        image = windowed(k * ramp[:, None])
        moved = np.linalg.norm(image, axis=0)
        # Independent whole-image circular cross-correlation along rows.
        lag = int(np.argmax([np.sum(moved * np.roll(mag, i, axis=0)) for i in range(N)]))
        lag = (lag + N//2) % N - N//2
        out[shift] = (lag, *estimate_control(coef, image))
    return out


def measure(raw, reference):
    images = {"main": {}, "repository": {}, "echo2": {}}
    errors = []
    for j, hz in enumerate(HZ.tolist()):
        k = kspace(raw, j, 1)
        images["main"][hz] = windowed(k)
        repo = pocs(k) if len(raw) == 6 else transform(k)
        images["repository"][hz] = repo
        diff = np.linalg.norm(repo, axis=0) - reference[j]
        errors.append(np.linalg.norm(diff) / np.linalg.norm(reference[j]))
        if hz == 0:
            synthetic = controls(k)
        if hz == 0 or hz in BANDS:
            images["echo2"][hz] = windowed(kspace(raw, j, 2))
    result = dict(errors=errors, synthetic=synthetic, main=evaluate(images["main"]),
                  column=evaluate(images["main"], column=True))
    for end in ("A", "B"):
        result[end] = evaluate(images["main"], end=end)
    for name, options in VARIANTS.items():
        args = options.copy()
        result[name] = evaluate(images[args.pop("source", "main")], **args)
    return result


def run(data):
    raw_dir = Path(os.getenv("VSMSI_RAW_DIR") or data)
    paths = sorted(raw_dir.glob("meas_MID*.dat"))
    mat = io.loadmat(data / "binshift_bins_echo1.mat", simplify_cells=True)
    files = np.column_stack((mat["files_pfa"], mat["files_full"])).ravel()
    if (len(paths) != 18 or [p.name for p in paths] != list(files)
            or not np.array_equal(mat["freq_hz"], HZ) or mat["echo_ms"] != 8
            or mat["bins"].shape != (100, 100, 12, 9, 2)):
        raise ValueError("Put the matching 18 meas_MID*.dat files in data/ or set VSMSI_RAW_DIR. Keep binshift_bins_echo1.mat (8 ms, original bin order) in --data.")
    saved = mat["bins"].reshape(N, N, 12, 18).transpose(3, 2, 0, 1).astype(float)
    records = {}
    for i, path in enumerate(paths):
        mid, raw = load_raw(path)
        if len(raw) != (6 if i % 2 == 0 else 10):
            raise ValueError(f"Check Full/PFA order for MID {mid}.")
        records[mid] = measure(raw, saved[i])
        print(f"Measured {i+1}/18 MID {mid}", flush=True)
    return records


def summary(records, name):
    rows = [r[name] for r in records.values() if np.isfinite(r[name]["slope"])]
    slopes = [a["slope"] for a in rows]
    return dict(valid=len(rows), both=sum(a["minus"] > max(a["zero"], a["plus"]) for a in rows),
                over_plus=sum(a["minus"] > a["plus"] for a in rows),
                over_zero=sum(a["minus"] > a["zero"] for a in rows),
                median=np.median(slopes) if slopes else np.nan,
                minimum=min(slopes, default=np.nan), maximum=max(slopes, default=np.nan))


def macros(records):
    main = [r["main"] for r in records.values()]
    stats = summary(records, "main")
    values = []

    def add(key, value, label):
        values.append(("nBsCoil" + key, str(value), label))

    add("N", len(main), "Acquisitions")
    add("Channels", COILS, "Receive channels")
    add("Both", stats["both"], "Negative beats both zero and positive")
    add("NegOverPos", stats["over_plus"], "Negative beats positive")
    add("NegOverZero", stats["over_zero"], "Negative beats zero")
    for key, label in (("Median", "median"), ("Min", "minimum"), ("Max", "maximum")):
        val = stats[label]
        add("Slope"+key, f"{val:.4f}", f"Signed {label} slope, rows/kHz")
        add("Slope"+key+"Pct", f"{100*abs(val)/THEORY:.2f}",
            f"Magnitude of signed {label} / {THEORY:.3f}, percent (number only)")
    for end, label in (("A", "row < 50"), ("B", "row >= 50")):
        sub = summary(records, end)
        for key, field, other in (("Pos", "over_plus", "positive"), ("Zero", "over_zero", "zero")):
            add(end+"NegOver"+key, sub[field], f"Separate fit, {label}, negative beats {other}")
    for key, field in (("Positive", "pos"), ("Negative", "neg")):
        add(key+"Slope", f"{np.median([a[field] for a in main]):.4f}",
            f"Median slope for {key.lower()} frequencies alone, rows/kHz")
    add("TestMin", min(a["test"] for a in main), "Fewest retained bin-pixels per acquisition")
    add("TestMax", max(a["test"] for a in main), "Most retained bin-pixels per acquisition")
    add("TestTotal", sum(a["test"] for a in main), "Total retained bin-pixels")
    add("Train", main[0]["train"], "Training pixels per acquisition, zero bin")
    add("Bins", len(BANDS), "Eligible bins including empty ones")
    add("ActiveBins", sum(any(a["counts"][f] for a in main) for f in BANDS),
        "Bins with retained points across the study")
    add("MinKHz", f"{MIN_HZ/1000:.1f}", "Inclusive lower bound on absolute frequency, kHz")
    # Robustness variants (B4), synthetic shifts (B3) and the column control (B5), added for Note S5.
    names = [n for n in VARIANTS if n != "swap"]
    sub = {n: summary(records, n) for n in names}
    add("VarN", len(names), "Variants other than exchanged column masks")
    add("VarValidMin", min(s["valid"] for s in sub.values()), "Fewest estimable acquisitions over these variants")
    add("VarNegOverPosMin", min(s["over_plus"] for s in sub.values()),
        "Fewest acquisitions in which negative beats positive, over these variants")
    add("VarNegOverZeroMinNotDegTwo", min(s["over_zero"] for n, s in sub.items() if n != "degree2"),
        "Fewest acquisitions in which negative beats zero, over these variants without degree 2")
    add("DegTwoNegOverZero", sub["degree2"]["over_zero"], "Degree 2, negative beats zero")
    swap = [r["swap"] for r in records.values()]
    add("SwapTestMin", min(a["test"] for a in swap), "Exchanged column masks, fewest test bin-pixels")
    add("SwapTestMax", max(a["test"] for a in swap), "Exchanged column masks, most test bin-pixels")
    add("PlantShift", max(CASES), "Magnitude of the synthetic shift, rows")
    for target, key in ((2, "Pos"), (-2, "Neg"), (0, "Zero")):
        est = [r["synthetic"][target][1] for r in records.values()]
        add("Plant"+key+"LagOk", sum(r["synthetic"][target][0] == target for r in records.values()),
            f"Synthetic shift {target:+d}: acquisitions whose correlation peak equals the shift")
        add("Plant"+key+"Min", f"{min(est):.2f}", f"Synthetic shift {target:+d}: smallest estimate, rows")
        add("Plant"+key+"Max", f"{max(est):.2f}", f"Synthetic shift {target:+d}: largest estimate, rows")
    col = summary(records, "column")
    add("ColNegOverPos", col["over_plus"], "Column control, negative beats positive")
    add("ColSlopeMedian", f"{col['median']:.3f}", "Column control, median slope, columns/kHz")
    # Short forms and further descriptive counts quoted in Note S5.
    for key, label in (("Median", "median"), ("Min", "minimum"), ("Max", "maximum")):
        add("Slope"+key+"Short", f"{stats[label]:.2f}", f"Signed {label} slope to two decimals, rows/kHz")
    for end in "AB":
        add(end+"SlopeMedianShort", f"{summary(records, end)['median']:.2f}",
            f"Separate fit, end {end}, median slope to two decimals, rows/kHz")
    cols = [r["column"] for r in records.values()]
    add("ColZeroBest", sum(a["zero"] > max(a["minus"], a["plus"]) for a in cols),
        "Column control, zero beats both negative and positive")
    add("ColSlopePositive", sum(a["slope"] > 0 for a in cols), "Column control, acquisitions with a positive slope")
    add("ColSlopePct", f"{100*abs(col['median'])/THEORY:.0f}",
        f"Column control, magnitude of the median slope / {THEORY:.3f}, percent (number only)")
    total = sum(a["test"] for a in main)
    low = sum(a["counts"][f] for a in main for f in BANDS if abs(f) == MIN_HZ)
    add("LowBinPct", f"{100*low/total:.0f}",
        "Retained bin-pixels from the two bins at the lower frequency bound, percent (number only)")
    return "\n".join([f"% {k} = {label}" for k, _, label in values] +
                     [f"\\newcommand{{\\{k}}}{{{v}}}" for k, v, _ in values]) + "\n"


def results(records, failures, elapsed):
    lines = [f"Python {sys.version.split()[0]} NumPy {np.__version__} SciPy {scipy.__version__}",
             f"Measurement and checks: {elapsed:.2f} s",
             "B1-B3 " + ("FAIL" if failures else "PASS"), *failures,
             "B4-B5 descriptive only. Slopes in pixels/kHz. Indices start at zero.",
             "Main: periodic Hamming, echo 1, degree 3, RSS >4e-6 train, >0.45e-6 test.",
             "Weights RSS squared. Candidates -0.520, 0, +0.520. Search +/-5 by 0.1.",
             "group valid both neg>pos neg>zero median signedMin signedMax"]
    groups = ("main", "A", "B", *VARIANTS, "column")
    for name in groups:
        lines.append(name + " " + " ".join(map(str, summary(records, name).values())))
    lines.append("B2 MID then relative L2 errors in Hz order " + " ".join(map(str, HZ)))
    for mid, item in records.items():
        lines.append(f"{mid} " + " ".join(map(str, item["errors"])))
    lines.append("B3 MID target correlationLag estimatedRows points")
    for mid, item in records.items():
        for target, (lag, estimate, count) in item["synthetic"].items():
            lines.append(f"{mid} {target} {lag} {estimate} {count}")
    lines.append("MID group train rank test minus zero plus slope positiveSlope negativeSlope "
                 "positiveShareOfSlopeDenominator countsByHz " + " ".join(map(str, BANDS)))
    for mid, item in records.items():
        for name in groups:
            row = item[name]
            fields = ("train", "rank", "test", "minus", "zero", "plus", "slope", "pos", "neg",
                      "pos_leverage")
            values = [row.get(k, np.nan) for k in fields] + list(row["counts"].values())
            lines.append(f"{mid} {name} " + " ".join(map(str, values)))
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True, help="Directory with MAT and (unless VSMSI_RAW_DIR is set) VD files")
    parser.add_argument("--out", type=Path, required=True, help="Destination for TXT and TeX")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    start = time.monotonic()
    records = run(args.data)
    failures = check(records)
    report = results(records, failures, time.monotonic() - start)
    (args.out / "binshift_coil_results.txt").write_text(report, encoding="utf-8")
    print(report.split("B2 MID")[0])
    if failures:
        sys.exit("Check reported mismatches before using any macros. No new TeX was written.")
    (args.out / "numbers_binshift_coil.tex").write_text(macros(records), encoding="ascii")


if __name__ == "__main__":
    main()
