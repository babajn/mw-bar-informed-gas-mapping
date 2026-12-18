import io
from pathlib import Path
import tomllib
import unittest

from astropy.io import fits
import numpy as np

from mw_kd import observed_kd


ROOT = Path(__file__).resolve().parents[1]


class TestObservedArea(unittest.TestCase):
    def test_face_on_surface_density_is_stable_when_pixel_widths_are_halved(self):
        with (ROOT / "configs" / "fig1.toml").open("rb") as stream:
            config = tomllib.load(stream)
        edges = np.array([-20.0, 20.0])
        distance = np.linspace(0.01, 20.0, 2000)
        r0 = config["r0_kpc"]
        v0 = config["v0_kms"]
        sin_lon = np.sin(np.deg2rad(30))
        tangent_radius = r0 * sin_lon

        def rotation_curve(radius):
            # A smooth mock sightline with a maximum near the tangent point.
            return radius / r0 * (v0 + (20 - (radius**2 - tangent_radius**2)) / sin_lon)

        def reconstruct(channels, latitudes, options):
            dv = 8.0 / channels
            db = 0.7 / latitudes
            hdu = fits.PrimaryHDU(np.ones((latitudes, 2, channels), dtype=np.float32))
            hdu.header["BUNIT"] = "K"
            axes = (
                ("VELO-LSR", 8.0 + dv / 2, dv),
                ("GLON-CAR", 30.0, 0.1),
                ("GLAT-CAR", -0.35 + db / 2, db),
            )
            for i, (axis, first, step) in enumerate(axes, 1):
                hdu.header[f"CTYPE{i}"] = axis
                hdu.header[f"CRPIX{i}"] = 1.0
                hdu.header[f"CRVAL{i}"] = first
                hdu.header[f"CDELT{i}"] = step

            cube = io.BytesIO()
            hdu.writeto(cube)
            cube.seek(0)
            mass = np.zeros((2, 1, 1))
            area = np.zeros_like(mass)
            with fits.open(cube, memmap=False) as hdus:
                observed_kd.accumulate_co(
                    hdus[0], mass, area, edges, distance, rotation_curve, config | options
                )
            return mass.sum(), mass.sum() / area.sum()

        default = reconstruct(12, 7, {})
        sky = reconstruct(12, 7, {"area_definition": "sky_footprint"})
        self.assertEqual(default, sky)
        options = {"area_definition": "face_on"}
        base_mass, base_density = reconstruct(12, 7, options)
        self.assertEqual(base_mass, sky[0])
        for channels, latitudes in ((24, 7), (12, 14), (24, 14)):
            with self.subTest(channels=channels, latitudes=latitudes):
                fine_mass, fine_density = reconstruct(channels, latitudes, options)
                self.assertEqual(fine_mass, reconstruct(channels, latitudes, {})[0])
                np.testing.assert_allclose(fine_density, base_density, rtol=0.05)
        np.testing.assert_allclose(reconstruct(24, 7, {})[1], sky[1] / 2, rtol=1e-6)

    def test_face_on_area_is_shared_by_latitude_and_accounts_for_clipping(self):
        config = {"r0_kpc": 0.0, "x_co_cm2_k_kms": 2e20, "helium_factor": 1.36}
        distance = 4.0
        dl = 0.01
        radial_width = 0.5
        brightness = np.array([[3.0], [1.0], [0.0], [np.nan]])
        area_pc2 = distance * dl * radial_width * 1e6
        for limit, cos_latitude, expected in (
            (5.0, [1.0, 1.0, 1.0, 1.0], area_pc2),
            (5.0, [0.75, 1.0, 1.0, 1.0], area_pc2 * (0.75 * 3 + 1) / 4),
            (3.5, [0.75, 1.0, 1.0, 1.0], area_pc2 * 0.75 * 3 / 4),
        ):
            with self.subTest(limit=limit, cos_latitude=cos_latitude):
                mass = np.zeros((1, 1))
                area = np.zeros_like(mass)
                observed_kd.deposit(
                    mass, area, np.array([-1.0, limit]), 0.0, dl, 0.01,
                    np.array([distance]), np.ones(1), brightness, np.array(cos_latitude),
                    1.0, config, radial_width_kpc=np.array([radial_width]),
                )
                self.assertAlmostEqual(area.sum(), expected)

    def test_face_on_width_caps_the_tangent_point(self):
        config = {"r0_kpc": 8.3, "v0_kms": 230.0, "radius_floor_kpc": 0.001}
        longitude = np.deg2rad(30)
        tangent = config["r0_kpc"] * np.cos(longitude)
        distance = tangent + np.arange(-2.0, 3.0) * 0.1
        solution = np.array([tangent])
        near, far = observed_kd.face_on_widths(
            longitude, distance, lambda radius: 230.0, config,
            solution, solution, dv=1.0, gradient_floor=10.0,
        )
        np.testing.assert_allclose([near[0], far[0]], [0.1, 0.1])
