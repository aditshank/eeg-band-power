---
name: eeg-band-power
description: Compute delta/theta/alpha/beta/gamma band power from single-channel EEG CSV recordings, with FFT-based PSD estimation and amplitude artifact rejection. Use when analyzing an EEG/EMG trace, comparing band ratios across conditions, or checking signal quality before downstream analysis.
license: MIT
compatibility: Python 3.9+, no third-party dependencies
metadata:
  author: Aditya Shankar
  version: 1.0.0
---

# EEG band power

Turn a raw single-channel EEG CSV into band power, relative share and a
theta/beta ratio. Everything is in `scripts/band_power.py`; there is nothing to
install.

## Workflow

1. **Confirm the sample rate before anything else.** Band edges are meaningless
   if `--fs` is wrong. Ask, or read it from the recording's metadata. The tool
   will not guess.
2. Run the analysis:

   ```
   python3 scripts/band_power.py recording.csv --fs 256
   ```

   Headerless CSVs (time, value) work as-is. For a named column in a headered
   CSV, pass `--column eeg`. A leading time column is ignored either way.
3. **Set the rejection threshold from the data, not from habit.** Print the
   peak-to-peak of a few segments first, then pass `--reject-uv` at roughly
   three times the clean-segment spread. A blink is 100-200 uV on a clean
   20-40 uV background; too low a threshold silently throws away most of the
   recording.
4. Read the output. `relative_pct` is the share of the 0.5-45 Hz total, so it
   sums to 100 and is the number to compare across conditions. `band_power_uv2`
   is absolute and only meaningful when the amplifier gain is already known.

## Rules

- Never report a ratio from a recording whose segments were mostly rejected.
  Check that absolute band powers are plausible (not all near zero) first.
- A 2 s window is the default because it is the shortest that resolves 0.5 Hz.
  Do not go below 1 s; the delta band will be empty.
- `--demo` runs a synthetic recording and is the fastest way to sanity-check a
  fresh machine. Use it to confirm the tool itself before trusting it on real
  data.
- The PSD is Welch's method with a Hann window at 50% overlap and one-sided
  doubling, so a pure sine of amplitude A returns A^2/2 of power. If a result
  is off by ~2x, the sample rate is wrong.

## Verification

`python3 -m unittest discover -s tests -v` -- the suite checks the FFT against a
naive DFT, recovers a known sine's power, and exercises artifact rejection.
