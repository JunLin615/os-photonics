"""Imported complex drives with an unused third mode. #7 8234595585."""
import json
import tempfile
from itertools import product
from pathlib import Path
from math import sqrt
from os_photonics.port_measurements import import_portfit
from os_photonics.port_report import solve


def study(path):
    channels = ["A", "B", "C"]
    for nm, sign, mw, amp in product((500, 1550), (-1, 1), (False, True), (0., .015, .1, .25)):
        spec = dict(channels=channels, kind="synthetic", instrument="simulation",
                    source="three channels", calibration="phase", length_unit="nm",
                    wave_unit="sqrt(mW/m)" if mw else "sqrt(W/m)",
                    phase="exp(-iwt)" if sign == -1 else "exp(+iwt)")
        lines = ["id,split,channel,wavelength,reference_plane,in_re,in_im,out_re,out_im"]
        mode = {}
        for name, phase in (("a", 0), ("b", 1), ("c", 1j)):
            split = "fit" if not phase else "holdout"
            mode[name] = {}
            for key in ("incident", "outgoing"):
                mode[name][key] = [[0, 0], [0, 0], [.2*phase.real, .2*phase.imag]]
            for key, x, y in zip(channels, (int(not phase), phase, 0), (0, 0, amp*phase.conjugate())):
                values = [x.real, -sign*x.imag, y.real, -sign*y.imag]
                row = ",".join(str(t*sqrt(1000 if mw else 1)) for t in values)
                lines.append(f"{name},{split},{key},{nm},0,{row}")
        path.write_text("\n".join(lines), encoding="utf-8")
        case = import_portfit(spec, path)
        for shared in (True, False):
            radii = {name: [.01 if shared or name == "a" else .21]*2 for name in mode}
            report = solve(request=case, calibration="synthetic phase drift", radii=radii,
                           modes=[mode] if shared else [], margin=1e-10)
            # Put half of the discrepancy on each side of diag(0,0,1).
            feasible = amp/2 <= radii["b"][0]
            yield dict(nm=nm, phase=sign, mw=mw, amplitude=amp, shared=shared,
                       explicit_completion=feasible, report=report)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as root:
        for r in study(Path(root)/"ports.csv"):
            print(json.dumps(r, allow_nan=False))
