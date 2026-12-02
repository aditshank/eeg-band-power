#!/usr/bin/env python3
"""Band power for single-channel EEG stored as CSV.

Delta, theta, alpha, beta and gamma power over sliding windows, with
peak-to-peak artifact rejection.

No third-party dependencies on purpose. The radix-2 FFT and the Welch-style
PSD estimate are implemented here so the tool runs on any machine that has
Python 3 at all -- lab laptops, CI runners, a locked-down machine where pip
install is not an option.

    python3 band_power.py recording.csv --fs 256
    python3 band_power.py --demo --json
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import random
import sys

BANDS = {
    "delta": (0.5, 4.0),
    "theta": (4.0, 8.0),
    "alpha": (8.0, 13.0),
    "beta": (13.0, 30.0),
    "gamma": (30.0, 45.0),
}


def fft(x):
    """Iterative radix-2 Cooley-Tukey FFT. Returns (real, imag) lists."""
    n = len(x)
    if n < 1 or n & (n - 1):
        raise ValueError("fft length must be a power of two, got %d" % n)
    re = [float(v) for v in x]
    im = [0.0] * n
    j = 0
    for i in range(1, n):
        bit = n >> 1
        while j & bit:
            j ^= bit
            bit >>= 1
        j |= bit
        if i < j:
            re[i], re[j] = re[j], re[i]
            im[i], im[j] = im[j], im[i]
    length = 2
    while length <= n:
        half = length >> 1
        for start in range(0, n, length):
            for k in range(half):
                ang = -2.0 * math.pi * k / length
                cr, ci = math.cos(ang), math.sin(ang)
                a, b = start + k, start + k + half
                vr = re[b] * cr - im[b] * ci
                vi = re[b] * ci + im[b] * cr
                re[b] = re[a] - vr
                im[b] = im[a] - vi
                re[a] += vr
                im[a] += vi
        length <<= 1
    return re, im


def hann(n):
    if n == 1:
        return [1.0]
    return [0.5 - 0.5 * math.cos(2.0 * math.pi * i / (n - 1)) for i in range(n)]


def welch_psd(signal, fs, window_s=2.0, overlap=0.5, reject_uv=None):
    """Return (freqs, psd) in signal-units^2/Hz. peak-to-peak > reject_uv drops a segment."""
    n = int(round(window_s * fs))
    if n < 8:
        raise ValueError("window too short for fs=%g (got %d samples)" % (fs, n))
    n = 1 << max(0, (n - 1).bit_length())  # round up to a power of two for the FFT
    step = max(1, int(round(n * (1.0 - overlap))))
    win = hann(n)
    win_gain = sum(v * v for v in win)  # compensates the window's coherent gain
    acc = [0.0] * (n // 2 + 1)
    used = rejected = 0
    for start in range(0, len(signal) - n + 1, step):
        seg = signal[start:start + n]
        if reject_uv is not None and (max(seg) - min(seg)) > reject_uv:
            rejected += 1
            continue
        mean = sum(seg) / n
        re, im = fft([(seg[i] - mean) * win[i] for i in range(n)])
        for k in range(n // 2 + 1):
            acc[k] += (re[k] * re[k] + im[k] * im[k]) / win_gain
        used += 1
    if used == 0:
        raise ValueError("every segment was rejected -- raise --reject-uv")
    freqs = [k * fs / n for k in range(n // 2 + 1)]
    psd = [p / (used * fs) for p in acc]
    return freqs, psd


def band_sum(freqs, psd, lo, hi, fs):
    """Band-limited power: one-sided PSD integrated over [lo, hi)."""
    df = freqs[1] - freqs[0]  # bin width
    top = len(freqs) - 1
    total = 0.0
    for k, f in enumerate(freqs):
        if lo <= f < hi:
            weight = 1.0 if k in (0, top) else 2.0  # fold negative frequencies
            total += weight * psd[k] * df
    return total


def analyze(signal, fs, window_s=2.0, overlap=0.5, reject_uv=None):
    freqs, psd = welch_psd(signal, fs, window_s, overlap, reject_uv)
    powers = {name: band_sum(freqs, psd, lo, hi, fs) for name, (lo, hi) in BANDS.items()}
    in_range = sum(powers.values())
    relative = {k: (100.0 * v / in_range if in_range > 0 else 0.0) for k, v in powers.items()}
    result = {
        "fs_hz": fs,
        "samples": len(signal),
        "duration_s": round(len(signal) / fs, 3),
        "window_s": window_s,
        "band_power_uv2": {k: round(v, 4) for k, v in powers.items()},
        "relative_pct": {k: round(v, 2) for k, v in relative.items()},
    }
    if powers["beta"] > 0:
        result["theta_beta_ratio"] = round(powers["theta"] / powers["beta"], 3)
    return result


def read_csv(path, column=None):
    """Two-column EEG CSV (time, value) or a named column via --column."""
    with open(path, newline="") as fh:
        rows = list(csv.reader(fh))
    if not rows:
        raise ValueError("empty file: %s" % path)
    head, body = rows[0], rows[1:]
    try:
        float(head[-1])
        body, head = rows, None  # headerless file
    except ValueError:
        pass
    if column is not None and head is not None:
        idx = head.index(column)
    else:
        idx = -1
    return [float(r[idx]) for r in body if r and r[idx].strip()]


def demo(n=6144, fs=256, seed=7):
    """A synthetic 24 s recording: alpha burst with drift, EMG-ish noise and one blink."""
    rng = random.Random(seed)
    sig = []
    for i in range(n):
        t = i / fs
        v = 12.0 * math.sin(2 * math.pi * 10 * t)
        v += 4.0 * math.sin(2 * math.pi * 6 * t)
        v += 1.5 * math.sin(2 * math.pi * 22 * t)
        v += 2.0 * math.sin(2 * math.pi * 0.4 * t)  # slow drift
        v += rng.gauss(0.0, 2.5)
        sig.append(v)
    lo, hi = int(9.0 * fs), int(9.4 * fs)  # one 400 ms blink artifact
    for i in range(lo, min(hi, n)):
        sig[i] += 140.0 * math.sin(math.pi * (i - lo) / (hi - lo))
    return sig


def main(argv=None):
    ap = argparse.ArgumentParser(description="EEG band power from a CSV recording.")
    ap.add_argument("csv", nargs="?", help="CSV file; omit when using --demo")
    ap.add_argument("--fs", type=float, default=256.0, help="sample rate in Hz (default 256)")
    ap.add_argument("--column", help="column name to read when the CSV has a header")
    ap.add_argument("--window", type=float, default=2.0, help="segment length in seconds")
    ap.add_argument("--overlap", type=float, default=0.5, help="segment overlap, 0-0.9")
    ap.add_argument("--reject-uv", type=float, help="drop segments with peak-to-peak above this")
    ap.add_argument("--demo", action="store_true", help="run on a synthetic recording")
    ap.add_argument("--json", action="store_true", help="machine-readable output")
    args = ap.parse_args(argv)

    if args.demo:
        signal = demo(fs=args.fs)
    elif args.csv:
        signal = read_csv(args.csv, args.column)
    else:
        ap.error("give a CSV file or --demo")

    result = analyze(signal, args.fs, args.window, args.overlap, args.reject_uv)
    if args.json:
        print(json.dumps(result, indent=2))
        return 0
    print("EEG band power  (%g Hz, %.2f s%s)"
          % (result["fs_hz"], result["duration_s"],
             ", artifact rejection on" if args.reject_uv else ""))
    print("%-8s %12s %8s" % ("band", "power(uV^2)", "share"))
    for name in BANDS:
        print("%-8s %12.4f %7.2f%%"
              % (name, result["band_power_uv2"][name], result["relative_pct"][name]))
    if "theta_beta_ratio" in result:
        print("\ntheta/beta ratio: %.3f" % result["theta_beta_ratio"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
