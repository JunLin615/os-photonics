"""Check installed discovery against evidence paths in the source tree."""
import json
from pathlib import Path
import re
import subprocess
import sys

from os_photonics.coverage import search

root = Path(__file__).resolve().parents[1]
rows = search()
assert rows and search("偏振") and search("FIBER") == search("fiber")
for row in rows:
    assert len(row) == 5 and all(row.values())
    files = re.findall(r"[a-z_]+/[a-z0-9_]+\.(?:py|cjs|md)", row["check"])
    assert files and all((root/name).is_file() for name in files), files
assert json.loads(subprocess.check_output(
    [sys.executable, "-I", "-m", "os_photonics", "--coverage", "开放"])) == search("开放")
