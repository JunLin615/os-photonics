"""Portable environment notes for trusted local archives."""
from importlib import metadata
import os
import re

from .study import engine


def _runtime(packages):
    versions = {}
    for name in packages:
        try:
            versions[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            versions[name] = None
    threads = {key: os.environ.get(key) for key in (
        "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")}
    return dict(distributions=versions, threads=threads)


def capture(*, name, revisions, packages=None):
    """Keep only explicit revision labels and named distributions, never install paths."""
    if not isinstance(name, str) or not name.strip():
        raise ValueError("project name required")
    if (not isinstance(revisions, dict) or "os-photonics" not in revisions
            or not all(isinstance(k,str) and k.strip() and isinstance(v,str)
                       and re.fullmatch("[0-9a-f]{40}", v) for k,v in revisions.items())):
        raise ValueError("declare full lowercase commit IDs including os-photonics")
    if packages is None:
        packages = []
    if not isinstance(packages, list) or not all(isinstance(p,str) and re.fullmatch(
            r"[a-zA-Z0-9]+(?:[-_.][a-zA-Z0-9]+)*", p) for p in packages):
        raise ValueError("list distribution names only")
    names = {"os-photonics", "numpy", "scipy", "python-flint"}
    names.update(re.sub("[-_.]", "-", p.lower()) for p in packages)
    return dict(schema="os-photonics/project/1", name=name, revisions=dict(revisions),
                **_runtime(sorted(names)))


def compare(manifest):
    """Compare runtime facts separately from caller-supplied revision labels."""
    project = manifest.get("project")
    if not project:
        return dict(status="unrecorded")
    if project["schema"] != "os-photonics/project/1":
        raise ValueError("unknown project schema")
    saved = manifest["engine"]
    now = engine()
    current = _runtime(project["distributions"])
    changes = []

    def diff(group, old, new):
        for key in sorted(old.keys() | new.keys()):
            if key not in old or key not in new or old[key] != new[key]:
                changes.append(dict(group=group, key=key, saved=old.get(key), current=new.get(key)))

    diff("runtime", {k:v for k,v in saved.items() if k not in ("packages","files_sha256")},
         {k:v for k,v in now.items() if k not in ("packages","files_sha256")})
    diff("files_sha256", saved["files_sha256"], now["files_sha256"])
    for group in current:
        diff(group, project[group], current[group])
    return dict(status="changed" if changes else "same", changes=changes,
                name=project["name"], declared_revisions=project["revisions"],
                saved_distributions=project["distributions"], saved_threads=project["threads"])
