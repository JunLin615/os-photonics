"""Offline Python interface to the bundled Node kernels."""
import json
import subprocess
from pathlib import Path


def solve(request):
    """Solve one JSON-compatible request or an ordered list of requests."""
    process = subprocess.run(
        ["node", str(Path(__file__).with_name("cli.cjs"))],
        input=json.dumps(request, allow_nan=False),
        capture_output=True, text=True, encoding="utf-8",
    )
    if process.returncode:
        raise ValueError(process.stderr.strip())
    return json.loads(process.stdout)
