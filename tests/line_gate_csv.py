"""Exercise acquisition ordering, exposure provenance and incomplete rows."""
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from os_photonics.line_gate_csv import read_gates

assets = Path(__file__).resolve().parents[1]/"examples"
source = assets/"line_gate.csv"
template = json.loads((assets/"line_gate_template.json").read_text())
expected = json.loads((assets/"line_segments.json").read_text())
args = dict(template=template, gate_ids=["early", "late"], instrument="synthetic balanced receiver")
out = read_gates(source, **args)
assert out["request"] == expected
assert out["sha256"] == hashlib.sha256(source.read_bytes()).hexdigest()
assert len(out["assignments"]) == 12 and out["assignments"][0]["line_index"] == 1
assert "counts" not in template["frame"]["power"]
text = source.read_text()
lines = text.splitlines()
with TemporaryDirectory() as directory:
    path = Path(directory)/"data.csv"
    path.write_text("\n".join([lines[0]]+lines[:0:-1]))
    assert read_gates(path, **args)["request"] == expected
    for bad, override in (
        (text, dict(template=expected)), (text, dict(gate_ids=["late", "late"])),
        (text.replace("synthetic", "measured", 1), {}),
        (text.replace("two lines", "other", 1), {}), (text.replace("late", "third", 1), {}),
        (text.replace("532.05", "531.950", 1), {}), (text.replace("532.05", "NaN", 1), {}),
        (text.replace("2178107770", "2.5"), {}), (text.replace("2178107770", "-1"), {}),
        (text.replace("c4", "c3"), {}), (text.replace(",,\n", ",1,\n", 1), {}),
        ("\n".join(l for l in lines if "power_dark" not in l), {}),
        ("\n".join(lines[:-1]), {}), (text+lines[1], {})):
        path.write_text(bad)
        try:
            read_gates(path, **dict(args, **override))
        except ValueError:
            continue
        raise AssertionError((bad, override))
    # Optional per-gate shutter rows follow the same ordering as quadratures.
    frame = template["frame"]
    gate = frame["phases"][0]
    gate["backgrounds"] = {k: dict(stable_dark=True, dark_duration_ratio=2, efficiency_error=0)
                           for k in ("signal", "pilot")}
    gate["equal_dark"] = False
    darks = [l.replace(",signal,", ",signal_dark,").replace(",pilot,", ",pilot_dark,")
             for l in lines if ",early," in l]
    path.write_text(text+"\n".join(darks))
    first = read_gates(path, **args)["request"]["frame"]["phases"][0]
    assert first["backgrounds"]["signal"]["dark_counts"] == first["counts"]
    assert first["backgrounds"]["pilot"]["dark_counts"] == first["pilot_counts"]
