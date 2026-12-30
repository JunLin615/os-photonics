"""Replay all installed Python guide examples, reporting failures together."""
import json
import subprocess
import sys
from importlib import import_module

from os_photonics.utilities import guide


def check(name, entry):
    page = guide(name)
    request = page["example"]
    proc = subprocess.run([sys.executable, "-I", "-m", entry["module"]],
                          input=json.dumps(request, allow_nan=False), text=True,
                          capture_output=True)
    if proc.returncode:
        raise RuntimeError(f"CLI exit {proc.returncode}: {proc.stderr.strip()}")
    actual = json.loads(proc.stdout)
    expected = getattr(import_module(entry["module"]), entry["function"])(**request)
    if actual != json.loads(json.dumps(expected, allow_nan=False)):
        raise AssertionError("CLI and callable disagree")
    return dict(name=name, status=actual["status"], requires=entry.get("requires_python_packages", []))


if __name__ == "__main__":
    failed = []
    for name, entry in guide().items():
        try:
            report = check(name, entry)
        except Exception as exc:
            failed.append(name)
            report = dict(name=name, error=f"{type(exc).__name__}: {exc}")
        print(json.dumps(report, allow_nan=False), flush=True)
    if failed:
        sys.exit("Failed guide replays: "+", ".join(failed))
