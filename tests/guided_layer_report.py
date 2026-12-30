"""Installed JSON report keeps resolution and compatibility claims separate."""
from importlib.util import find_spec
import json
from subprocess import check_output
import sys
from tempfile import TemporaryDirectory
from os_photonics.guided_layer_report import assess, example


def run():
    cli = [sys.executable, "-I", "-m", "os_photonics.guided_layer_report"]
    with TemporaryDirectory() as root:
        assert json.loads(check_output(cli+["--example"], cwd=root)) == example()
        for ratio, status in ((".04", "exit"), (".09", "unresolved")):
            case = dict(example(), max_ratio=ratio, segments=32, steps=12, pieces=2)
            row = assess(**case)
            assert row == json.loads(check_output(cli, input=json.dumps(case), text=True, cwd=root))
            assert row["input"] == case and row["limit_s"] is row["physical_peak_K"] is None
            if find_spec("flint") is None:
                assert row["status"] == "missing_dependency"
                continue
            assert row["status"] == "reported"
            assert len(row["common"]["blocks"]["blocks"]) == 2
            for family, keys in (("common", ("separate_bounds", "blocks", "chord")),
                                 ("independent", ("single", "subdivided"))):
                for key in keys:
                    assert row[family][key]["status"] == status
    for bad in (dict(bits=32), dict(pieces=0), dict(preheat=False)):
        try:
            assess(**dict(example(), **bad))
        except ValueError:
            continue
        raise AssertionError(bad)


if __name__ == "__main__":
    run()
