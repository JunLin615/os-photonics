"""Portable environment notes for trusted local archives."""
from importlib import metadata
import hashlib
import os
import platform
import sysconfig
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


def _native(names):
    """Hash installed extension and bundled shared-library bytes without loading them."""
    facts = dict(compiler=platform.python_compiler(), abi=sysconfig.get_config_var("SOABI"),
                 libc=list(platform.libc_ver()))
    for name in names:
        try:
            files = metadata.files(name)
        except metadata.PackageNotFoundError:
            files = None
        libraries = []
        for item in files or []:
            if not re.search(r"\.(?:so(?:\.\d+)*|pyd|dll|dylib)$", item.name, re.I):
                continue
            digest = hashlib.sha256()
            try:
                with item.locate().open("rb") as stream:
                    for block in iter(lambda: stream.read(1024*1024), b""):
                        digest.update(block)
                value = digest.hexdigest()
            except OSError:
                value = None
            libraries.append(dict(file=item.name, sha256=value))
        facts["package:"+name] = sorted(libraries, key=lambda x:x["file"]) if files is not None else None
    return facts


def _peers(names):
    """Identify installed peer source/data changes even at a constant version."""
    result = {}
    for name in sorted({"os-physics", "os-optics", "os-optics-lc"}.intersection(names)):
        try:
            files = metadata.files(name)
        except metadata.PackageNotFoundError:
            files = None
        parts = []
        for item in files or ():
            if item.parts[0] != name.replace("-", "_") or item.suffix not in (
                    ".py", ".json", ".toml", ".js", ".txt", ".csv"):
                continue
            try:
                parts.append((str(item), hashlib.sha256(item.read_binary()).hexdigest()))
            except OSError:
                parts = []
                break
        result[name] = (dict(files=len(parts), sha256=hashlib.sha256(
            repr(sorted(parts)).encode()).hexdigest()) if parts else None)
    return result


def capture(*, name, revisions, packages=None, native=False):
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
    if type(native) is not bool:
        raise ValueError("native must be boolean")
    return dict(schema="os-photonics/project/1", name=name, revisions=dict(revisions),
                **_runtime(sorted(names)), peer_sources=_peers(names), **(dict(native=_native(sorted(names))) if native else {}))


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
    if "peer_sources" in project:
        current["peer_sources"] = _peers(project["distributions"])
    if "native" in project:
        current["native"] = _native(project["distributions"])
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
