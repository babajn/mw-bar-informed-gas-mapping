import errno
import hashlib
import inspect
import json
import os
from pathlib import Path
import re
import shutil
from contextlib import contextmanager
from tempfile import NamedTemporaryFile
from time import sleep

_CACHE_FORMAT = "mw_kd-bikd-cache-v1"
_BATCH_NUMBER = r"-?[0-9]+(?:\.[0-9]+)?(?:e[+-][0-9]+)?"
_BATCH_NAME = re.compile(rf"omega-({_BATCH_NUMBER})_time-({_BATCH_NUMBER})\.npy")


def cache_identity(record, modules):
    """Key BIKD maps by computation inputs and code rather than file locations."""
    inputs = {
        role: [
            {"relative_path": item["relative_path"] if role.endswith("_snapshot") else None,
             "bytes": item["bytes"], "sha256": item["sha256"]}
            for item in items
        ]
        for role, items in record["inputs"].items()
        if role != "fig8c_potential"
    }
    computation = {
        **{key: record[key] for key in ("config", "python", "packages")},
        "inputs": inputs,
    }
    fingerprint = hashlib.sha256(json.dumps(computation, sort_keys=True).encode())
    for module in modules:
        fingerprint.update(inspect.getsource(module).encode())
    return fingerprint.hexdigest()[:20], inputs


def _lock(stream):
    if os.name == "nt":
        import msvcrt

        stream.seek(0)
        while True:
            try:
                msvcrt.locking(stream.fileno(), msvcrt.LK_NBLCK, 1)
                return
            except OSError as exc:
                if exc.errno not in (errno.EACCES, errno.EDEADLK):
                    raise
                sleep(0.1)
    else:
        import fcntl

        fcntl.flock(stream, fcntl.LOCK_EX)


def _legacy_cache(path):
    try:
        batches = list(path.iterdir())
        for batch in batches:
            match = _BATCH_NAME.fullmatch(batch.name)
            if (match is None or any(f"{float(value):g}" != value for value in match.groups())
                    or batch.is_symlink() or not batch.is_file()):
                return False
            with batch.open("rb") as stream:
                if stream.read(6) != b"\x93NUMPY":
                    return False
    except OSError:
        return False
    return bool(batches)


def _managed_cache(path):
    if (not re.fullmatch(r"[0-9a-f]{20}", path.name) or path.is_symlink()
            or not path.is_dir() or path.resolve().parent != path.parent.resolve()):
        return False
    marker = path / "inputs.json"
    if marker.is_symlink():
        return False
    if not marker.exists():
        return _legacy_cache(path)
    if not marker.is_file():
        return False
    try:
        record = json.loads(marker.read_text())
    except (OSError, UnicodeError, json.JSONDecodeError):
        return False
    return (isinstance(record, dict) and record.get("format") == _CACHE_FORMAT
            and record.get("cache_key") == path.name and "inputs" in record)


@contextmanager
def lock_bikd_outputs(root):
    """Serialize BIKD computation and plotting for one output directory."""
    root.mkdir(parents=True, exist_ok=True)
    lock = root / ".lock"
    if lock.is_symlink():
        raise ValueError(f"Expected a non-symlink cache lock: {lock}")
    with lock.open("a+b") as stream:
        _lock(stream)
        yield


@contextmanager
def cache_session(root, key, inputs, *, clear=False):
    """Protect cached batches and figure outputs from concurrent BIKD runs."""
    if clear and (root.is_symlink() or root.resolve().parent != root.parent.resolve()):
        raise ValueError("--clear-cache requires a non-symlink cache directory")
    with lock_bikd_outputs(root):
        path = root / key
        if path.is_symlink() or path.resolve().parent != root.resolve():
            raise ValueError(f"Expected a non-symlink cache entry: {path}")
        path.mkdir(exist_ok=True)
        with NamedTemporaryFile(dir=path, delete=False, mode="w", encoding="utf-8") as temporary:
            marker = path / "inputs.json"
            marker_target = Path(temporary.name)
            try:
                temporary.write(json.dumps(
                    {"format": _CACHE_FORMAT, "cache_key": key, "inputs": inputs}, indent=2,
                ) + "\n")
                temporary.close()
                marker_target.replace(marker)
            finally:
                marker_target.unlink(missing_ok=True)
        if clear:
            for candidate in root.iterdir():
                if candidate != path and _managed_cache(candidate):
                    shutil.rmtree(candidate)
                    print(f"Removed stale BIKD cache: {candidate}", flush=True)
        yield path
