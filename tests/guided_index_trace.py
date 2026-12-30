"""Read installed index radii and keep optical inverse failures unresolved."""
import json
from importlib.util import find_spec
import subprocess
import sys
from os_photonics.guided_trace_report import assess, example


def run():
    case = dict(example(), phase=True, radius_ppm=5000, index_micro=[1000, 100])
    cli = [sys.executable, "-I", "-m", "os_photonics.guided_trace_report"]
    result = assess(**case)
    assert json.loads(subprocess.check_output(cli, input=json.dumps(case), text=True)) == result
    assert result["input"] == case
    if any(find_spec(name) is None for name in ("numpy", "scipy", "flint")):
        assert result["status"] == "missing_dependency" and result["limit_s"] is None
        return
    assert result["status"] == "exit"
    assert result["conditional"]["index_micro"] == [1000, 100]
    failure = assess(**dict(case, index_micro=[1_500_000, 100]))
    assert failure["status"] == "unresolved" and failure["limit_s"] is None
    assert "inverse" in failure["conditional"]["reason"]
    for bad in (dict(phase=False), dict(index_micro=[False, 1])):
        try:
            assess(**dict(case, **bad))
        except ValueError:
            continue
        raise AssertionError(bad)


if __name__ == "__main__":
    run()
