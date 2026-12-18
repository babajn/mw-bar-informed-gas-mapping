import argparse
import contextlib
import hashlib
import io
import json
from pathlib import Path
import tempfile
import tomllib
import unittest
from unittest.mock import patch

from astropy.io import fits
import numpy as np

from mw_kd import __main__ as cli
from mw_kd.bikd import Observation, deposit_footprints, prepare_model, prepare_observation
from mw_kd.co_fits import axis_scale


ROOT = Path(__file__).resolve().parents[1]


class BIKDHiTests(unittest.TestCase):
    def setUp(self):
        with (ROOT / "configs" / "bikd_hi.toml").open("rb") as stream:
            self.config = tomllib.load(stream)

    def test_atomic_gas_uses_one_hydrogen_atom_per_column_particle(self):
        dl = 0.01
        distances = np.array([1.0, 2.0])
        observation = Observation(np.array([0.0]), dl, distances, None, [])
        model = prepare_model(observation, np.linspace(-12, 12, 25), self.config)
        expected = 1.823e18 * 1.6735575e-24 / 1.98847e33 * (distances * 3.085677581e21)**2 * dl
        np.testing.assert_allclose(model.mass_factor, expected)

    def test_hi_observation_applies_survey_selection_and_keeps_empty_coverage(self):
        values = np.full((3, 3, 3), 100.0)
        values[1, 0, 1] = 2.0
        values[1, 1, 1] = 0.1  # Observed but below the LAB brightness threshold.
        hdu = fits.PrimaryHDU(values)
        hdu.header["BUNIT"] = "K"
        for i, (ctype, start, spacing) in enumerate(
            (("VELO-LSR", -300., 300.), ("GLON-CAR", 180., -180.), ("GLAT-CAR", -20., 20.)), 1
        ):
            hdu.header[f"CTYPE{i}"] = ctype
            hdu.header[f"CRVAL{i}"] = start
            hdu.header[f"CRPIX{i}"] = 1.
            hdu.header[f"CDELT{i}"] = spacing
        with tempfile.TemporaryDirectory() as tmp:
            cube = Path(tmp) / "hi.fits"
            hdu.writeto(cube)
            obs = prepare_observation(cube, self.config)
        np.testing.assert_allclose(obs.longitude, [np.pi, 0.])
        np.testing.assert_array_equal(obs.observed, True)
        np.testing.assert_array_equal(obs.sightlines[0].velocity, [0.])
        np.testing.assert_allclose(obs.sightlines[0].emission, 2. * 300. * np.deg2rad(20.))
        self.assertEqual(obs.sightlines[1].velocity.size, 0)

    def test_lab_axis_units(self):
        self.assertEqual(axis_scale({"CUNIT1": "M/S"}, 1, "km/s"), 1e-3)
        self.assertEqual(axis_scale({"CUNIT2": "DEG"}, 2, "deg"), 1.)

    def test_radial_subsamples_preserve_mass_and_area_and_reduce_missed_pixels(self):
        config = {**self.config, "r0_kpc": 0.0}
        config.pop("footprint_radial_subsamples", None)
        distance = np.arange(1.0, 7.1, 1.5)
        xy = np.arange(-10.0, 11.0)
        intensity = np.ones((1, distance.size))
        observed = np.ones(intensity.shape, dtype=bool)
        observation = Observation(np.deg2rad([36.0]), 0.01, distance, None, [], observed)
        implicit = prepare_model(observation, xy, config)
        explicit = prepare_model(observation, xy, {**config, "footprint_radial_subsamples": 1})
        split = prepare_model(observation, xy, {**config, "footprint_radial_subsamples": 2})
        for before, after in zip(implicit.projection, explicit.projection, strict=True):
            np.testing.assert_array_equal(before, after)
        mass, area = deposit_footprints(intensity, implicit, "accumulate", observed)
        split_mass, split_area = deposit_footprints(intensity, split, "accumulate", observed)
        self.assertGreater(np.count_nonzero(split_area), np.count_nonzero(area))
        np.testing.assert_allclose([split_mass.sum(), split_area.sum()], [mass.sum(), area.sum()])

    def test_verification_uses_raw_lab_hash_without_normalized_cube(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            config_path = root / "hi.toml"
            config_path.write_text(
                'barred_potential = "bar.ini"\nsnapshot_directory = "run"\n'
                'pattern_speeds_kms_kpc = [37.5]\nsnapshot_times_myr = [300]\n',
                encoding="utf-8",
            )
            with config_path.open("rb") as stream:
                config = tomllib.load(stream)
            raw = root / "survey-download.fit"
            snapshots = root / "snapshots"
            paths = cli.paths_for(argparse.Namespace(
                figure="bikd-hi", snapshot_root=snapshots, potential_dir=root,
                verify_inputs=True, hi_raw_cube=raw,
            ), config)
            entries = []
            for role, files in paths.items():
                for path in files:
                    path.parent.mkdir(parents=True, exist_ok=True)
                    path.write_bytes(b"raw")
                    name = "lab2.fit" if role == "bikd_hi_raw_cube" else cli.relative_input_path(
                        role, path, snapshots,
                    )
                    entries.append({"role": role, "path": name, "bytes": 3,
                                    "sha256": hashlib.sha256(b"raw").hexdigest()})
            (root / "inputs.sha256.json").write_text(json.dumps(entries), encoding="utf-8")
            arguments = [
                "mw_kd", "bikd-hi", "--verify-inputs", "--hi-raw-cube", str(raw),
                "--snapshot-root", str(snapshots), "--potential-dir", str(root),
                "--config", str(config_path),
            ]
            with patch.object(cli, "ROOT", root), patch("sys.argv", arguments):
                with contextlib.redirect_stdout(io.StringIO()) as verified:
                    cli.main()
                self.assertIn("OK bikd_hi_raw_cube", verified.getvalue())
                raw.write_bytes(b"bad")
                with contextlib.redirect_stderr(io.StringIO()) as rejected, self.assertRaises(SystemExit):
                    cli.main()
                self.assertIn("SHA-256 mismatch", rejected.getvalue())
