import json
import os
from pathlib import Path
import shutil
import tempfile
from threading import Event, Thread
import unittest
from unittest.mock import patch

import numpy as np

from mw_kd.__main__ import metadata, validate_bikd_config
from mw_kd.cache import cache_identity, cache_session


class CacheTests(unittest.TestCase):
    @patch("mw_kd.__main__.agama_version", return_value="1.0 test build")
    def test_copied_inputs_with_different_mtimes_reuse_existing_cache(self, _):
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            old_root = directory / "original"
            relative = Path("model/out/snapshot.dat")
            snapshot = old_root / relative
            snapshot.parent.mkdir(parents=True)
            snapshot.write_bytes(b"test snapshot")
            cube = directory / "original.fits"
            cube.write_bytes(b"test observation")
            potential = directory / "bar.ini"
            potential.write_bytes(b"plotting potential")
            paths = {"fig8c_snapshot": [snapshot], "fig8c_co": [cube], "fig8c_potential": [potential]}
            config = {"helium_factor": 1.36}
            first = metadata(paths, config, old_root)
            first_key, first_inputs = cache_identity(first, ())
            cache_root = directory / "cache"
            with cache_session(cache_root, first_key, first_inputs) as path:
                (path / "omega-37.5_time-300.npy").write_bytes(b"complete map batch")

            new_root = directory / "copied"
            moved_snapshot = new_root / relative
            moved_snapshot.parent.mkdir(parents=True)
            shutil.copyfile(snapshot, moved_snapshot)
            old_time = snapshot.stat().st_mtime
            os.utime(moved_snapshot, (old_time - 120.0, old_time - 120.0))
            moved_cube = directory / "copy.fits"
            shutil.copyfile(cube, moved_cube)
            paths.update(fig8c_snapshot=[moved_snapshot], fig8c_co=[moved_cube])
            moved = metadata(paths, config, new_root)
            key, inputs = cache_identity(moved, ())
            self.assertNotEqual(first["inputs"], moved["inputs"])
            self.assertEqual(key, first_key)
            self.assertEqual(inputs, first_inputs)
            snapshot_record = moved["inputs"]["fig8c_snapshot"][0]
            self.assertEqual(snapshot_record["relative_path"], relative.as_posix())
            self.assertEqual(len(snapshot_record["sha256"]), 64)
            self.assertEqual(moved["agama"], "1.0 test build")
            with cache_session(cache_root, key, inputs) as path:
                self.assertEqual((path / "omega-37.5_time-300.npy").read_bytes(), b"complete map batch")
                self.assertEqual(json.loads((path / "inputs.json").read_text())["inputs"], first_inputs)

            # Replacing data without changing its byte count or mtime still changes the key.
            stats = moved_snapshot.stat()
            moved_snapshot.write_bytes(b"Test snapshot")
            os.utime(moved_snapshot, ns=(stats.st_atime_ns, stats.st_mtime_ns))
            changed = metadata(paths, config, new_root)
            self.assertNotEqual(cache_identity(changed, ())[0], key)
            self.assertNotEqual(cache_identity(moved | {"config": {"helium_factor": 1.0}}, ())[0], key)

    def test_clear_cache_removes_recognized_stale_entries(self):
        with tempfile.TemporaryDirectory() as temporary:
            cache_root = Path(temporary)
            unmanaged = cache_root / ("c" * 20)
            unmanaged.mkdir()
            legacy = cache_root / ("d" * 20)
            legacy.mkdir()
            np.save(legacy / "omega-37.5_time-300.npy", np.ones((2, 2)))
            mixed = cache_root / ("e" * 20)
            mixed.mkdir()
            np.save(mixed / "omega-37.5_time-300.npy", np.ones((2, 2)))
            (mixed / "notes.txt").touch()
            marked_invalid = cache_root / ("f" * 20)
            marked_invalid.mkdir()
            np.save(marked_invalid / "omega-37.5_time-300.npy", np.ones((2, 2)))
            (marked_invalid / "inputs.json").write_text("{}")
            malformed = cache_root / ("0" * 20)
            malformed.mkdir()
            (malformed / "omega-37.5_time-300.npy").write_bytes(b"unknown file content")
            (cache_root / "notes.txt").touch()
            with cache_session(cache_root, "a" * 20, {}) as stale:
                (stale / "partial.npy").touch()
            with cache_session(cache_root, "b" * 20, {}) as current:
                (current / "complete.npy").touch()
            with cache_session(cache_root, "b" * 20, {}, clear=True):
                self.assertTrue((current / "complete.npy").exists())
                self.assertFalse(stale.exists())
                self.assertFalse(legacy.exists())
                self.assertTrue(unmanaged.is_dir())
                self.assertTrue(mixed.is_dir())
                self.assertTrue(marked_invalid.is_dir())
                self.assertTrue(malformed.is_dir())
                self.assertTrue((cache_root / "notes.txt").is_file())

    def test_clear_cache_keeps_symlinked_entries(self):
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            outside = directory / "outside"
            outside.mkdir()
            batch = outside / "omega-37.5_time-300.npy"
            np.save(batch, np.ones((2, 2)))
            cache_root = directory / "cache"
            cache_root.mkdir()
            linked_cache = cache_root / ("c" * 20)
            legacy = cache_root / ("d" * 20)
            legacy.mkdir()
            linked_batch = legacy / batch.name
            try:
                linked_cache.symlink_to(outside, target_is_directory=True)
                linked_batch.symlink_to(batch)
            except OSError:
                self.skipTest("Symbolic link creation is unavailable")
            with cache_session(cache_root, "a" * 20, {}, clear=True):
                self.assertTrue(linked_cache.is_symlink())
                self.assertTrue(linked_batch.is_symlink())
                self.assertTrue(batch.is_file())

    def test_clear_waits_for_an_active_cache_session(self):
        with tempfile.TemporaryDirectory() as temporary:
            cache_root = Path(temporary)
            started = Event()
            cleared = Event()

            def clear():
                started.set()
                with cache_session(cache_root, "b" * 20, {}, clear=True):
                    cleared.set()

            new_session = Thread(target=clear, daemon=True)
            with cache_session(cache_root, "a" * 20, {}) as active:
                new_session.start()
                self.assertTrue(started.wait(5))
                self.assertFalse(cleared.wait(0.1))
                self.assertTrue(active.is_dir())
            new_session.join(5)
            self.assertTrue(cleared.is_set())
            self.assertFalse(active.exists())

    def test_paper_text_placeholder_requires_an_explicit_helium_factor(self):
        with self.assertRaisesRegex(ValueError, "undecided.*Copy the TOML"):
            validate_bikd_config({"helium_factor": "<<要決定>>"})
        validate_bikd_config({"helium_factor": 1.0})


if __name__ == "__main__":
    unittest.main()
