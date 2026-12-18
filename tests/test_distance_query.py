import json
from pathlib import Path
import tempfile
import tomllib
import unittest

import numpy as np
from scipy.spatial import cKDTree

from mw_kd import bikd, bikd_distance_query, distance_query
from mw_kd.inputs import Snapshot
from mw_kd.kd_error_query import KDErrorLookup


ROOT = Path(__file__).resolve().parents[1]
LOOKUP = ROOT / "reference_distributions" / "fig5_kd_lookup.npz"


class KDErrorLookupTests(unittest.TestCase):
    def setUp(self):
        self.lookup = KDErrorLookup(LOOKUP)

    def test_bundled_lookup_records_relative_inputs(self):
        metadata = self.lookup.metadata
        self.assertFalse(Path(metadata["snapshot"]).is_absolute())
        self.assertEqual(metadata["latitude_limit_deg"], 1.0)
        self.assertAlmostEqual(metadata["v0_kms"], 229.533, places=3)

    def test_adopted_distance_transforms_one_probability_distribution(self):
        result = self.lookup.query(-27.0, -77.5, d_kd_kpc=9.85)
        self.assertAlmostEqual(result.probability.sum(), 1.0)
        np.testing.assert_allclose(result.signed_error_lo_kpc, 9.85 - result.true_distance_hi_kpc)
        np.testing.assert_allclose(result.relative_error_lo, 9.85 / result.true_distance_hi_kpc - 1)
        quantiles = result.quantiles()
        self.assertTrue(np.all(np.diff(quantiles["true_distance_kpc"]) >= 0))
        self.assertTrue(np.all(np.diff(quantiles["signed_error_kpc"]) >= 0))
        np.testing.assert_allclose(quantiles["signed_error_kpc"],
                                   9.85 - quantiles["true_distance_kpc"][::-1])

    def test_circular_branches_share_the_true_distance_distribution(self):
        near = self.lookup.query(-27.0, -77.5, branch="near")
        far = self.lookup.query(-27.0, -77.5, branch="far")
        self.assertLess(near.d_kd_kpc, far.d_kd_kpc)
        np.testing.assert_array_equal(near.probability, far.probability)
        curve = self.lookup._rotation_curve(None)
        r0, v0 = 8.3, self.lookup.metadata["v0_kms"]
        ell = np.deg2rad(-27.0)
        for distance in (near.d_kd_kpc, far.d_kd_kpc):
            x, y = -distance * np.sin(ell), -r0 + distance * np.cos(ell)
            radius = np.hypot(x, y)
            model = (r0 * curve(radius) / radius - v0) * np.sin(ell)
            self.assertAlmostEqual(float(model), -77.5, places=6)

    def test_queries_outside_the_calibration_are_rejected(self):
        with self.assertRaisesRegex(ValueError, "outside the lookup"):
            self.lookup.query(100.0, 0.0, d_kd_kpc=1.0)
        with self.assertRaisesRegex(ValueError, "requires at least"):
            self.lookup.query(30.0, -100.0, branch="near")
        with self.assertRaisesRegex(ValueError, "exactly one"):
            self.lookup.query(-27.0, -77.5)
        with self.assertRaisesRegex(ValueError, "Latitude"):
            self.lookup.query(-27.0, -77.5, d_kd_kpc=9.85, latitude_deg=1.5)

    def test_command_line_writes_json(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "source.json"
            distance_query.main(["kd", "--l-deg", "-27", "--v-lsr-kms", "-77.5",
                                 "--d-kd-kpc", "9.85", "--output", str(output)])
            result = json.loads(output.read_text())
        self.assertEqual(result["method"], "kd_error")
        self.assertAlmostEqual(sum(result["probability"]), 1.0)
        self.assertEqual(result["longitude_bin_deg"], [-27.5, -26.5])


class BIKDQueryTests(unittest.TestCase):
    def test_sparse_velocity_field_matches_the_map_field_on_required_nodes(self):
        config = tomllib.loads((ROOT / "configs" / "fig8c.toml").read_text())
        config["velocity_neighbors"] = 8
        rng = np.random.default_rng(3)
        snapshot = Snapshot(rng.uniform(-2, 2, (400, 3)), rng.normal(0, 50, (400, 3)),
                            rng.uniform(1, 2, 400))
        tree = cKDTree(snapshot.position[:, :2])
        xy = np.linspace(-2, 2, 41)
        distance = np.arange(6.0, 10.5, 0.05)
        sightlines = bikd_distance_query._prepare_sightlines(
            np.deg2rad([5.0, -8.0]), np.zeros(2), np.array([40.0, -30.0]), distance, xy, config,
        )
        theta = np.deg2rad(20.0)
        sparse = bikd_distance_query._sparse_velocity_field(snapshot, tree, theta, sightlines, config)
        full = bikd.grid_velocity(snapshot, tree, theta, xy, config)
        iy, ix = np.divmod(sightlines.nodes, len(xy))
        self.assertGreater(len(sightlines.nodes), 0)
        np.testing.assert_allclose(sparse[iy, ix], full[iy, ix], equal_nan=True)


if __name__ == "__main__":
    unittest.main()
