"""Resolve every advertised entry in an installed development environment."""
from importlib import import_module
from pathlib import Path

import os_photonics
from os_photonics.coverage import search

root = Path(__file__).resolve().parents[1]
examples = os_photonics.solve(dict(task="examples"))
resolved = set()
for row in search():
    for item in row["entry"].split(", "):
        # Option names and command flags follow the callable, separated by space.
        name = item.split()[0]
        if name.startswith(("docs/", "examples/")):
            assert (root/name).is_file(), name
            continue
        if name in examples:
            assert examples[name]["task"]==name
        else:
            module, _, function = name.rpartition(".")
            package = import_module("os_photonics."+module) if module else os_photonics
            assert callable(getattr(package,function,None)), name
        resolved.add(name)
print(len(search()),len(resolved))
