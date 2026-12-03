"""Shared helpers for locating the project, reading its configuration, and checking paths.

Imported by run_benchmark.py and several helper scripts. Importing it has no side effects.
"""

from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent


def local_path(value):
    """Resolve a path relative to the project root, and refuse any path that leaves the project.

    Used for every location the pipeline writes to, so outputs cannot land outside the repository.
    """
    path = Path(value).expanduser()
    if not path.is_absolute():
        path = ROOT / path
    path = path.resolve()
    if not path.is_relative_to(ROOT):
        raise ValueError(f"Path must stay inside this project: {path}")
    return path


def load_config(path=None):
    """Return the run settings as a dictionary.

    Later sources override earlier ones: config/default.json, then config/host.local.json
    (machine-specific, not tracked by Git) if it exists, then the optional file passed as path.
    """
    default = ROOT / "config/default.json"
    config = json.loads(default.read_text())
    host = ROOT / "config/host.local.json"
    if host.exists():
        config.update(json.loads(host.read_text()))
    if path is not None and Path(path).resolve() != default:
        config.update(json.loads(Path(path).read_text()))
    return config


def input_file(folder, name):
    """Return folder/name, or folder/name.gz when only the compressed copy exists."""
    path = Path(folder) / name
    compressed = path.with_name(path.name + ".gz")
    return compressed if not path.exists() and compressed.exists() else path


def check_output_tree(path):
    """Resolve an output folder and refuse it if any existing symbolic link inside it points
    outside the project, which would otherwise redirect generated files elsewhere."""
    path = local_path(path)
    if path.exists():
        for child in path.rglob("*"):
            if child.is_symlink():
                local_path(child)
    return path


def authorized_input_path(value):
    """Resolve an input folder, which (unlike outputs) may lie outside the project.

    Restricted patient data are read in place and are never copied into the repository.
    """
    path = Path(value).expanduser()
    return (ROOT / path).resolve() if not path.is_absolute() else path.resolve()
