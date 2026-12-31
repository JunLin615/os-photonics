"""Both installed utilities remain callable without optional NumPy."""
import sys

from os_photonics.utilities import guide

sys.modules["numpy"] = None
from os_photonics import wedge, wedge_system

for utility in (wedge,wedge_system):
    request = guide(utility.__name__.split(".")[-1])["example"]
    assert utility.solve(**request) == dict(status="missing_dependency",package="numpy")
