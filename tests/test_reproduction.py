import json
from pathlib import Path
import tempfile
import tomllib
import unittest

from astropy.io import fits
import numpy as np
from scipy.spatial import cKDTree

from mw_kd import bikd, kd, observed_kd
from mw_kd.inputs import Snapshot, ensemble_snapshots

ROOT = Path(__file__).resolve().parents[1]


def config(name):
    with (ROOT / "configs" / f"{name}.toml").open("rb") as stream:
        return tomllib.load(stream)


class FigureTests(unittest.TestCase):
    def test_observed_kd_near_far_and_forbidden_channels(self):
        settings = config("fig1")
        r0, v0 = settings["r0_kpc"], 230.0
        settings["v0_kms"] = v0
        longitude = np.deg2rad(30)
        distance = np.linspace(0.01, 40.0, 4000)
        near_expected = 4.0
        far_expected = 2 * r0 * np.cos(longitude) - near_expected
        radius = np.hypot(-near_expected * np.sin(longitude), -r0 + near_expected * np.cos(longitude))
        channel = (v0 * r0 / radius - v0) * np.sin(longitude)
        near, far, forbidden = observed_kd.kinematic_branches(
            longitude, np.array([channel, 120.0, 200.0]), distance, lambda r: v0, settings
        )
        np.testing.assert_allclose([near[0], far[0]], [near_expected, far_expected], atol=0.01)
        self.assertTrue(np.isnan(near[1]))
        self.assertTrue(np.isnan(far[1]))
        self.assertAlmostEqual(near[2], r0 * np.cos(longitude), places=2)
        self.assertTrue(np.isnan(far[2]))
        np.testing.assert_array_equal(forbidden, [False, False, True])

    def test_observed_kd_fits_latitude_profile_and_equal_split(self):
        settings = config("fig1")
        sin_lat = np.sin(np.deg2rad(np.linspace(-5, 5, 81)))
        near = np.array([3.0, 6.0, np.nan, 3.0])
        far = np.array([11.0, 6.7, 12.0, 11.0])
        k = np.arccosh(np.sqrt(2)) / settings["vertical_half_width_kpc"]
        mixture = 3 / np.cosh(k * sin_lat * near[0])**2 + 1 / np.cosh(k * sin_lat * far[0])**2
        brightness = np.column_stack((mixture, mixture, mixture, mixture))
        brightness[4:, 3] = np.nan
        weights = observed_kd.near_far_weights(brightness, sin_lat, near, far, 1.3, settings)
        np.testing.assert_allclose(weights, [[0.75, 0.5, 0.0, np.nan], [0.25, 0.5, 1.0, np.nan]])

    def test_observed_kd_accumulates_voxel_area_for_repeated_pixels(self):
        settings = config("fig1")
        edges = np.linspace(-12, 12, 49)
        mass, area = np.zeros((48, 48)), np.zeros((48, 48))
        observed_kd.deposit(
            mass, area, edges, 0.4, 0.001, 0.002, np.array([4.0, 4.0]), np.array([0.5, 1.0]),
            np.array([[0.2, 0.2], [np.nan, 0.3]]), np.array([1.0, 0.98]), 1.3, settings,
        )
        self.assertAlmostEqual(area.sum(), 4.0**2 * 0.001 * 0.002 * 1e6 * (1.5 + 0.98**2))
        self.assertEqual(np.count_nonzero(area), 1)
        self.assertGreater(mass.sum(), 0.0)

    def test_kd_chooses_the_nearest_true_distance_branch(self):
        settings = config("fig5")
        r0, speed = settings["r0_kpc"], 230.0
        longitude = np.deg2rad(30.0)
        near = 4.0
        far = 2 * r0 * np.cos(longitude) - near
        position = np.array([near, far])[:, None] * [-np.sin(longitude), np.cos(longitude), 0]
        position += [0, -r0, 0]
        radius = np.linalg.norm(position[:, :2], axis=1)
        velocity = speed * position[:, [1, 0, 2]] / radius[:, None] * [1, -1, 0]
        distance, inferred, _ = kd.infer_distances(position, velocity, lambda r: speed, settings, speed)
        np.testing.assert_allclose(inferred, distance, atol=0.04)

    def test_ensemble_paths_match_manifest(self):
        settings = config("fig8c")
        sources = list(ensemble_snapshots(settings))
        self.assertEqual(len(sources) * len(settings["bar_angles_deg"]), 150)
        manifest = json.loads((ROOT / "inputs.sha256.json").read_text())
        expected = {row["path"] for row in manifest if row["role"] == "fig8c_snapshot"}
        self.assertEqual({str(path) for _, _, path in sources}, expected)

    def test_pixel_percentiles_ignore_missing_models(self):
        maps = np.array([[[1., np.nan, np.nan]], [[5., 9., np.nan]], [[11., 15., np.nan]]])
        p16, p84 = bikd.pixel_percentiles(maps, np.isfinite(maps).sum(axis=0))
        np.testing.assert_allclose(p16, [[2.28, 9.96, np.nan]])
        np.testing.assert_allclose(p84, [[9.08, 14.04, np.nan]])

    def test_bikd_keeps_last_positive_bin_for_a_repeated_footprint_pixel(self):
        distance = np.array([0.01, 0.02, 0.03, 0.04])
        observation = bikd.Observation(np.array([0.]), 0.002, distance, None, None)
        xy = np.linspace(-12, 12, 481)
        model = bikd.prepare_model(observation, xy, config("fig8c"))
        mass, area = bikd.deposit_footprints(np.array([[1., 2., 3., 0.]]), model)
        np.testing.assert_allclose(mass[mass > 0], model.mass_factor[[1, 2]] * [2., 3.])
        np.testing.assert_allclose(area[area > 0], model.area[[1, 2]])

    def test_bikd_fits_scale_and_reconstruction(self):
        settings = config("fig8c") | {"co_height_max_kpc": 0.20, "velocity_neighbors": 2,
                                       "velocity_smoothing_kpc": 2, "distance_max_kpc": 2.0}
        raw = np.full((3, 2, 3), -32768, dtype=np.int16)
        raw[1, :, 1] = [10, 20]
        hdu = fits.PrimaryHDU(raw)
        hdu.header["BUNIT"] = "K"
        hdu.header["BSCALE"], hdu.header["BZERO"], hdu.header["BLANK"] = 0.5, 1., -32768
        for i, ctype, crval, cdelt, crpix in (
            (1, "VELO-LSR", -10, 10, 1),
            (2, "GLON-CAR", 20, -10, 1),
            (3, "GLAT-CAR", 0, 0.1, 2),
        ):
            hdu.header[f"CTYPE{i}"] = ctype
            hdu.header[f"CRVAL{i}"] = crval
            hdu.header[f"CDELT{i}"] = cdelt
            hdu.header[f"CRPIX{i}"] = crpix
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "co.fits"
            hdu.writeto(path)
            observation = bikd.prepare_observation(path, settings)
        self.assertEqual(len(observation.sightlines[0].velocity), 1)
        self.assertAlmostEqual(observation.sightlines[0].emission[0, -1], 6 * 10 * np.deg2rad(0.1))
        xy = np.linspace(-12, 12, 49)
        snapshot = Snapshot(np.array([[0, -8, 0], [0, -7, 0]]),
                            np.array([[-235, 10, 0], [-230, -5, 0]]), np.ones(2))
        tree = cKDTree(snapshot.position[:, :2])
        field = bikd.grid_velocity(snapshot, tree, 0., xy, settings)
        prepared = bikd.prepare_model(observation, xy, settings)
        output = bikd.reconstruct(field, xy, observation, prepared, settings)
        self.assertTrue(np.isfinite(output).any())
        self.assertGreater(np.nanmax(output), 0.)
        distribution = bikd.posterior(np.array([-2., 10.]), np.arange(5), 25.0, np.log(np.arange(1, 6)))
        np.testing.assert_allclose(distribution.sum(axis=1), 1.)


if __name__ == "__main__":
    unittest.main()
