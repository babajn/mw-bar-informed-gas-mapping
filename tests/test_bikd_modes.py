from pathlib import Path
import tempfile
import tomllib
import unittest
from unittest.mock import patch

from astropy.io import fits
import numpy as np

from mw_kd import bikd
from mw_kd.inputs import Snapshot


def settings():
    path = Path(__file__).resolve().parents[1] / "configs" / "fig8c.toml"
    return tomllib.loads(path.read_text())


def write_partial_cube(path, brightness, latitude=0.0):
    hdu = fits.PrimaryHDU(brightness)
    hdu.header["BUNIT"] = "K"
    for index, axis, start, step in (
        (1, "VELO-LSR", -10, 10),
        (2, "GLON-CAR", 0, 15),
        (3, "GLAT-CAR", latitude, 0.1),
    ):
        hdu.header[f"CTYPE{index}"] = axis
        hdu.header[f"CRVAL{index}"] = start
        hdu.header[f"CDELT{index}"] = step
        hdu.header[f"CRPIX{index}"] = 1
    hdu.writeto(path)


class BIKDModesTests(unittest.TestCase):
    def test_accumulate_adds_every_contribution_to_repeated_pixels(self):
        distance = np.array([0.01, 0.02, 0.03, 0.04])
        observation = bikd.Observation(np.array([0.]), 0.002, distance, None, None)
        model = bikd.prepare_model(observation, np.linspace(-12, 12, 481), settings())
        brightness = np.array([[1., 2., 3., 0.]])

        mass, area = bikd.deposit_footprints(brightness, model, update="accumulate")
        expected_mass = brightness.ravel() * model.mass_factor
        np.testing.assert_allclose(mass[mass > 0], [expected_mass[:2].sum(), expected_mass[2]])
        np.testing.assert_allclose(area[area > 0], [model.area[:2].sum(), model.area[2]])

    def test_archived_updates_keep_signal_when_a_later_bin_is_empty(self):
        distance = np.array([0.01, 0.02, 0.03, 0.04])
        observation = bikd.Observation(np.array([0.]), 0.002, distance, None, None)
        model = bikd.prepare_model(observation, np.linspace(-12, 12, 481), settings())
        observed = np.array([[True, True, True, False]])
        brightness = np.array([[2., 0., 0., 0.]])

        mass, area = bikd.deposit_footprints(brightness, model, observed=observed)
        np.testing.assert_allclose(mass[area > 0], [2 * model.mass_factor[0], 0.])
        np.testing.assert_allclose(area[area > 0], model.area[[0, 2]])

        mass, area = bikd.deposit_footprints(brightness, model, update="accumulate", observed=observed)
        np.testing.assert_allclose(mass[area > 0], [2 * model.mass_factor[0], 0.])
        np.testing.assert_allclose(area[area > 0], [model.area[:2].sum(), model.area[2]])

    def test_observed_empty_pixels_are_zero_and_unobserved_pixels_are_nan(self):
        config = settings() | {
            "empty_observed_pixels": "zero",
            "footprint_update": "accumulate",
            "pattern_speeds_kms_kpc": [37.5],
            "snapshot_times_myr": [300],
            "bar_angles_deg": [25.0],
            "distance_min_kpc": 0.5,
            "distance_max_kpc": 2.5,
            "distance_step_kpc": 0.5,
            "map_max_kpc": 10.0,
            "map_points": 201,
        }
        snapshot = Snapshot(np.array([[0., -8., 0.]]), np.array([[-235., 10., 0.]]), np.ones(1))
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            cube = root / "co.fits"
            write_partial_cube(cube, np.array([[[0., 0., 0.], [np.nan, np.nan, np.nan]]]))
            with patch.object(bikd, "read_snapshot", return_value=snapshot):
                result = bikd.compute(root, cube, config, 1, root / "cache")

        mean = result["mean_density_msun_pc2"]
        observed = result["observed_mask"]
        xy = result["xy_kpc"]
        inside = np.argmin(abs(xy + 6.3)), np.argmin(abs(xy))
        outside = np.argmin(abs(xy + 6.4)), np.argmin(abs(xy + 0.5))
        self.assertEqual(mean[inside], 0.)
        self.assertTrue(np.isnan(mean[outside]))
        np.testing.assert_array_equal(observed, np.isfinite(mean))
        np.testing.assert_array_equal(result["models_per_pixel"], observed.astype(int))
        radial = result["radial_mean_msun_pc2"]
        self.assertTrue(np.isfinite(radial).any())
        np.testing.assert_array_equal(radial[np.isfinite(radial)], 0.)

    def test_finite_data_outside_the_latitude_slab_do_not_count_as_coverage(self):
        config = settings() | {
            "empty_observed_pixels": "zero",
            "distance_min_kpc": 1.0,
            "distance_max_kpc": 5.0,
            "distance_step_kpc": 1.0,
        }
        with tempfile.TemporaryDirectory() as directory:
            cube = Path(directory) / "co.fits"
            write_partial_cube(cube, np.zeros((1, 1, 2)), latitude=3.0)
            observation = bikd.prepare_observation(cube, config)
        np.testing.assert_array_equal(observation.observed[0], [True, True, False, False, False])
