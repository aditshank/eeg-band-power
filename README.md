# eeg-band-power

Band power from a single-channel EEG recording — delta through gamma, with
artifact rejection, in pure Python.

Everything is standard library. The radix-2 FFT and the Welch PSD estimate are
implemented in the script, so the tool runs on any machine that has Python 3:
a lab laptop, a CI runner, or a locked-down system where `pip install` is not an
option.

```
$ python3 scripts/band_power.py --demo --fs 256
EEG band power  (256 Hz, 24.00 s)
band      power(uV^2)    share
delta        139.4472   62.31%
theta          9.2455    4.13%
alpha         72.3341   32.32%
beta           2.0262    0.91%
gamma          0.7511    0.34%

theta/beta ratio: 4.563

$ python3 scripts/band_power.py --demo --fs 256 --reject-uv 60
EEG band power  (256 Hz, 24.00 s, artifact rejection on)
band      power(uV^2)    share
delta          1.3168    1.55%
theta          8.5542   10.07%
alpha         72.2831   85.13%
beta           2.0009    2.36%
gamma          0.7520    0.89%

theta/beta ratio: 4.275
```

The synthetic recording is a 10 Hz alpha rhythm with drift, noise, and one
400 ms blink. Without rejection the blink's low-frequency energy dominates —
delta claims 62% of the spectrum and the alpha rhythm is buried. With a 60 uV
peak-to-peak threshold the blink is dropped and alpha comes back to 85%. That is
the whole reason artifact rejection exists, and it is the first thing to check
before trusting any band ratio.

## Usage

```
python3 scripts/band_power.py recording.csv --fs 256
python3 scripts/band_power.py recording.csv --fs 256 --reject-uv 60 --json
python3 scripts/band_power.py --demo --fs 512
```

| flag | why |
|---|---|
| `--fs` | sample rate in Hz. Band edges are meaningless without it |
| `--column eeg` | read a named column from a headered CSV |
| `--reject-uv 60` | drop segments with peak-to-peak above the threshold |
| `--window 2` | segment length in seconds (2 s resolves 0.5 Hz) |
| `--json` | machine-readable output, for a batch run |

Headerless CSVs (time, value) work as-is; a leading time column is ignored.

## Signal path

1. Split the trace into 2 s segments at 50% overlap.
2. Drop any segment whose peak-to-peak amplitude exceeds `--reject-uv`.
3. Remove the segment mean and apply a Hann window.
4. Radix-2 FFT, magnitude squared, average across segments.
5. Integrate the one-sided PSD over each band.

The one-sided doubling means a pure sine of amplitude *A* returns *A²/2* of
power — a property the test suite checks directly, since it is the fastest way
to catch a wrong sample rate or a broken window correction.

## Use it as a Claude Code skill

The repo root *is* the skill (`SKILL.md`):

```
git clone https://github.com/aditshank/eeg-band-power.git ~/.claude/skills/eeg-band-power
```

Claude then loads it for EEG/EMG analysis, and follows the rules in `SKILL.md` —
confirm the sample rate before anything else, set the rejection threshold from
the data rather than habit, and never quote a band ratio from a recording whose
segments were mostly rejected.

## Tests

```
python3 -m unittest discover -s tests -v
```

7 tests: the FFT is checked against a naive DFT, a known sine's power is
recovered from the PSD, the 10 Hz tone is confirmed to land in alpha, artifact
rejection is shown to lower total power, and the all-segments-rejected case
raises instead of returning garbage.

## Notes

- Relative band power is the share of the 0.5–45 Hz total and sums to 100%, so
  it is the number to compare across conditions. Absolute power is only
  meaningful when the amplifier gain is already known.
- The PSD is Welch's method; a longer window gives finer frequency resolution
  at the cost of fewer segments to average.
