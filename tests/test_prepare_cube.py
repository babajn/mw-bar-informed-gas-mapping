import tempfile
from pathlib import Path
import tomllib
import unittest

from astropy.io import fits
import numpy as np

from mw_kd.bikd import prepare_observation
from mw_kd.co_fits import validate_co_header
from mw_kd.prepare_cube import convert_cube


ROOT = Path(__file__).resolve().parents[1]


def make_cube(values, axis_order, *, legacy=False, frame="LSRK"):
    hdu = fits.PrimaryHDU(values)
    hdu.header["BUNIT"] = "K" if legacy else "K (Tmb)"
    if frame:
        hdu.header["SPECSYS"] = frame
    axes = {
        "v": ("VELO-LSR", "km/s", -10., 10.) if legacy else ("VRAD", "m/s", -10000., 10000.),
        "l": ("GLON-CAR", "deg", 30., -0.125),
        "b": ("GLAT-CAR", "deg", -0.2, 0.1),
    }
    for index, label in enumerate(axis_order, 1):
        ctype, unit, reference, step = axes[label]
        hdu.header[f"CTYPE{index}"] = ctype
        hdu.header[f"CUNIT{index}"] = unit
        hdu.header[f"CRVAL{index}"] = reference
        hdu.header[f"CRPIX{index}"] = 1.
        hdu.header[f"CDELT{index}"] = step
    return hdu


class PrepareCubeTests(unittest.TestCase):
    def test_converted_survey_matches_legacy_cube(self):
        values = np.arange(5 * 3 * 7, dtype=np.float32).reshape(5, 3, 7) / 10
        values[0, 0] = np.nan
        with (ROOT / "configs" / "fig8c.toml").open("rb") as stream:
            config = tomllib.load(stream)
        with tempfile.TemporaryDirectory() as tmp:
            original, survey, converted = [Path(tmp) / f"{name}.fits" for name in ("dame", "survey", "converted")]
            make_cube(values, "vlb", legacy=True, frame=None).writeto(original)
            make_cube(values.transpose(2, 0, 1), "lbv").writeto(survey)
            convert_cube(survey, converted)
            with fits.open(converted) as hdus:
                header = hdus[0].header
                self.assertEqual(header["BUNIT"], "K")
                self.assertEqual(header["CUNIT1"], "km/s")
                np.testing.assert_array_equal(hdus[0].data, values)
            expected = prepare_observation(original, config)
            actual = prepare_observation(converted, config)
        np.testing.assert_array_equal(actual.longitude, expected.longitude)
        np.testing.assert_array_equal(actual.distance, expected.distance)
        np.testing.assert_array_equal(actual.slab_index, expected.slab_index)
        for actual_sightline, expected_sightline in zip(actual.sightlines, expected.sightlines):
            for actual_array, expected_array in zip(actual_sightline, expected_sightline):
                np.testing.assert_array_equal(actual_array, expected_array)

    def test_refuses_rotation_and_warns_for_another_velocity_frame(self):
        hdu = make_cube(np.ones((2, 3, 4)), "vlb", frame="BARYCENT")
        with self.assertRaisesRegex(ValueError, "LSRK"):
            validate_co_header(hdu)
        with self.assertWarnsRegex(UserWarning, "LSRK"):
            validate_co_header(hdu, allow_reorder=True)
        hdu.header["SPECSYS"] = "LSRK"
        hdu.header["PC2_3"] = 0.1
        with self.assertRaisesRegex(ValueError, "regridded"):
            validate_co_header(hdu, allow_reorder=True)

    def test_diagonal_cd_and_main_beam_correction(self):
        hdu = make_cube(np.ones((2, 3, 4)), "vlb")
        hdu.header["BUNIT"] = "K (TA*)"
        for index in (1, 2, 3):
            hdu.header[f"CD{index}_{index}"] = hdu.header.pop(f"CDELT{index}")
        with tempfile.TemporaryDirectory() as tmp:
            source, destination = Path(tmp) / "source.fits", Path(tmp) / "output.fits"
            hdu.writeto(source)
            convert_cube(source, destination, main_beam_efficiency=0.5)
            with fits.open(destination) as hdus:
                corrected = hdus[0]
                self.assertEqual(corrected.header["CDELT1"], 10.0)
                self.assertEqual(corrected.header["BUNIT"], "K")
                self.assertIn("efficiency 0.5", str(corrected.header["HISTORY"]))
                np.testing.assert_array_equal(corrected.data, 2.0)

    def test_antenna_temperature_requires_efficiency_before_conversion(self):
        hdu = make_cube(np.ones((2, 3, 4)), "vlb")
        hdu.header["BUNIT"] = "K (TA*)"
        with tempfile.TemporaryDirectory() as tmp:
            source, destination = Path(tmp) / "source.fits", Path(tmp) / "output.fits"
            hdu.writeto(source)
            with self.assertRaisesRegex(ValueError, "Specify --main-beam-efficiency"):
                convert_cube(source, destination)
            self.assertFalse(destination.exists())

    def test_readers_reject_antenna_temperature_labels(self):
        hdu = make_cube(np.ones((2, 3, 4)), "vlb")
        for label in ("K (TA*)", "K TA", "K (T_A*)", "K Ta*", "T_A*"):
            with self.subTest(label=label):
                hdu.header["BUNIT"] = label
                with self.assertRaisesRegex(ValueError, r"mw_kd\.prepare_cube .*--main-beam-efficiency"):
                    validate_co_header(hdu)

    def test_antenna_temperature_shorthand_is_convertible(self):
        hdu = make_cube(np.ones((2, 3, 4)), "vlb")
        hdu.header["BUNIT"] = "Ta*"
        with tempfile.TemporaryDirectory() as tmp:
            source, destination = Path(tmp) / "source.fits", Path(tmp) / "output.fits"
            hdu.writeto(source)
            convert_cube(source, destination, main_beam_efficiency=0.5)
            with fits.open(destination) as hdus:
                self.assertEqual(hdus[0].header["BUNIT"], "K")
                np.testing.assert_array_equal(hdus[0].data, 2.0)

    def test_main_beam_temperature_requires_force_to_apply_efficiency(self):
        hdu = make_cube(np.ones((2, 3, 4)), "vlb")
        with tempfile.TemporaryDirectory() as tmp:
            source, destination = Path(tmp) / "source.fits", Path(tmp) / "output.fits"
            for label in ("K (Tmb)", "K"):
                with self.subTest(label=label):
                    hdu.header["BUNIT"] = label
                    hdu.writeto(source, overwrite=True)
                    with self.assertRaisesRegex(ValueError, "--force-main-beam-efficiency"):
                        convert_cube(source, destination, main_beam_efficiency=0.5)
                    self.assertFalse(destination.exists())
                    convert_cube(source, destination, main_beam_efficiency=0.5,
                                 force_main_beam_efficiency=True)
                    with fits.open(destination) as hdus:
                        self.assertEqual(hdus[0].header["BUNIT"], "K")
                        np.testing.assert_array_equal(hdus[0].data, 2.0)
                    destination.unlink()
