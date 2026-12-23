#!/usr/bin/env python3
import pathlib
import sys
import unittest
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "scripts"))
from pax_utils import hhmmss_to_seconds, reconstruct_clock, expected_weekday, circular_interpolate


class PaxTimeTests(unittest.TestCase):
    def test_hhmmss(self):
        self.assertEqual(hhmmss_to_seconds("00:00:00"), 0)
        self.assertEqual(hhmmss_to_seconds("17:30:00"), 63000)
        self.assertEqual(hhmmss_to_seconds(" 9:23:00"), 9 * 3600 + 23 * 60)
        with self.assertRaises(ValueError):
            hhmmss_to_seconds("24:00:00")

    def test_midnight_wrap(self):
        day, sec, minute, bin5 = reconstruct_clock(
            np.array([23 * 3600 + 59 * 60, 23 * 3600 + 59 * 60]),
            np.array([0, 4800]),
        )
        np.testing.assert_array_equal(day, [1, 2])
        np.testing.assert_array_equal(minute, [1439, 0])
        np.testing.assert_array_equal(bin5, [287, 0])

    def test_weekday_wrap(self):
        np.testing.assert_array_equal(expected_weekday([7, 7, 7], [1, 2, 3]), [7, 1, 2])

    def test_circular_interpolation(self):
        x = np.array([np.nan, 1.0, 2.0, 3.0, np.nan])
        y = circular_interpolate(x)
        self.assertTrue(np.all(np.isfinite(y)))
        np.testing.assert_array_equal(y[1:4], [1.0, 2.0, 3.0])


if __name__ == "__main__":
    unittest.main()
