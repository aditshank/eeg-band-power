"""Checks for band_power.py. Run: python3 -m unittest discover -s tests -v"""
import math
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
import band_power as bp  # noqa: E402


def naive_dft(x):
    n = len(x)
    out = []
    for k in range(n):
        s = sum(x[t] * complex(math.cos(-2 * math.pi * k * t / n),
                               math.sin(-2 * math.pi * k * t / n)) for t in range(n))
        out.append(s)
    return out


class FftTest(unittest.TestCase):
    def test_matches_naive_dft(self):
        x = [1.0, -2.0, 3.5, 0.25, -1.75, 4.0, 0.5, -3.0]
        re, im = bp.fft(x)
        for got, want in zip([complex(r, i) for r, i in zip(re, im)], naive_dft(x)):
            self.assertAlmostEqual(got.real, want.real, places=9)
            self.assertAlmostEqual(got.imag, want.imag, places=9)

    def test_rejects_non_power_of_two(self):
        with self.assertRaises(ValueError):
            bp.fft([1.0, 2.0, 3.0])


class PowerTest(unittest.TestCase):
    def test_sine_amplitude_recovers_variance(self):
        """A pure sine of amplitude A carries A^2/2 of power -- the PSD must agree."""
        fs, amp, freq = 256.0, 3.0, 12.0
        sig = [amp * math.sin(2 * math.pi * freq * i / fs) for i in range(int(fs * 8))]
        got = bp.analyze(sig, fs, window_s=2.0)["band_power_uv2"]["alpha"]
        self.assertAlmostEqual(got, amp * amp / 2, delta=0.05 * amp * amp / 2)

    def test_ten_hz_sine_lands_in_alpha(self):
        fs = 256.0
        sig = [5.0 * math.sin(2 * math.pi * 10 * i / fs) for i in range(int(fs * 8))]
        rel = bp.analyze(sig, fs, window_s=2.0)["relative_pct"]
        self.assertGreater(rel["alpha"], 95.0)

    def test_artifact_rejection_drops_the_blink(self):
        sig = bp.demo(n=int(256 * 12), fs=256.0, seed=3)
        spans = list(range(0, len(sig) - 512 + 1, 256))
        clean = sum(1 for s in spans if max(sig[s:s + 512]) - min(sig[s:s + 512]) <= 60.0)
        _freqs, psd_rejected = bp.welch_psd(sig, 256.0, 2.0, 0.5, reject_uv=60.0)
        _freqs, psd_all = bp.welch_psd(sig, 256.0, 2.0, 0.5, reject_uv=None)
        self.assertLess(clean, len(spans))  # the demo really does contain an artifact
        total_rejected = sum(psd_rejected[1:-1])
        total_all = sum(psd_all[1:-1])
        self.assertLess(total_rejected, total_all)

    def test_all_segments_rejected_is_an_error(self):
        sig = [500.0 if i % 100 == 0 else 0.0 for i in range(1024)]
        with self.assertRaises(ValueError):
            bp.welch_psd(sig, 256.0, 1.0, 0.5, reject_uv=1.0)

    def test_json_shape(self):
        out = bp.analyze(bp.demo(n=2048, fs=256.0), 256.0)
        self.assertEqual(sorted(out["relative_pct"]), sorted(bp.BANDS))
        self.assertAlmostEqual(sum(out["relative_pct"].values()), 100.0, places=1)


if __name__ == "__main__":
    unittest.main()
