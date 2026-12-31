"""Installed multi-mode converter, file ordering, cutoff and spectral export."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from os_photonics.touchstone import export_snp, read_snp, solve

root = Path(__file__).resolve().parents[1]/"examples"/"touchstone"
case = json.loads((root/"modes.json").read_text())
device = root/"converter.s4p"
for component in case["components"]:
    component["text"] = device.read_bytes()
report = solve(**case)
assert report["status"] == "partial" and report["solved"] == 2
assert report["uncovered"][0]["frequency_Hz"] == "194000000000000"
for i, row in enumerate(report["samples"]):
    assert row["channels"] == ["L0", "L1", "R0", "R1"]
    a, b = [complex(*p["samples"][i]["through"]) for p in report["paths"]]
    # Rotation, two independent TE phases, rotation. Reverse attenuates twice.
    assert abs(complex(*row["S"][2][0]) - (.64*a-.36*b)) < 1e-14
    assert abs(complex(*row["S"][3][0]) - .48*(a+b)) < 1e-14
    assert abs(complex(*row["S"][0][2]) - .25*a) < 1e-14
    assert abs(complex(*row["S"][1][3]) - .25*b) < 1e-14
    assert abs(sum(abs(complex(*x))**2 for x in row["outgoing"])-1) < 1e-14

with TemporaryDirectory() as tmp:
    path = Path(tmp)/"new.s4p"
    run = subprocess.run([sys.executable, "-I", "-m", "os_photonics.touchstone",
                          "--export", path, device, device], text=True, capture_output=True,
                         input=(root/"modes.json").read_text(), check=True)
    exported = json.loads(run.stdout)["export"]
    table = read_snp(**exported, text=path.read_bytes())
    assert [s["S"] for s in table["samples"]] == [s["S"] for s in report["samples"]]

for link in case["links"]:
    link["slab"]["thickness_nm"] = 561
cut = solve(**case)
assert cut["solved"] == 1
assert cut["samples"][1]["missing_modes"] == [dict(link_index=1, reason="cutoff")]
assert len(read_snp(**export_snp(cut))["samples"]) == 1

for n in (1, 3, 5, 8, 9):
    lines = []
    for i in range(n):
        for j in range(0, n, 4):
            lines.append(" ".join(f"{i} {k}" for k in range(j, min(j+4, n))))
    component = dict(component, channels=list(map(str, range(n))), reference_planes_nm=[0]*n,
                     text="# GHz S RI R 50\n193000 "+"\n".join(lines))
    saved = export_snp(solve(components=[component]), phase="exp(+iwt)")
    assert read_snp(**saved)["samples"][0]["S"] == [[[i, j] for j in range(n)] for i in range(n)]
    if n > 1:
        try:
            read_snp(**dict(component, text=component["text"].rsplit("\n", 1)[0]))
        except ValueError:
            pass
        else:
            raise AssertionError("truncated matrix accepted")
