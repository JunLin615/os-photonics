"""Synthetic matched angular collection, #1110 comment 8225240367."""
from os_photonics import solve
from os_photonics.shell_ports import collect
from vector_shell import COARSE, FINE, N, material
from shell_focus import LIGHT


def trial(radius, basis, j, centered=False):
    charge = (1 if basis == "radial" else -1) if j else 0
    focus = [0]*3 if centered or not j else [25, -12, 40]
    rows = []
    for grid, r, a, polar, az in [(COARSE, 8, 21, 12, 29), (FINE, 12, 33, 18, 43)]:
        beam = dict(**LIGHT, basis=basis, charge=charge, focus_nm=focus, radial=r, azimuth=a)
        particle = dict(**grid, radius_nm=radius, core=N,
                        shell_index=lambda p: material(p, .003 if j else 0, j))
        rows.append(collect(beam=beam, particle=particle, charges=range(-4, 5),
                            polar=polar, azimuth=az))
    a, b = rows
    sides = ("forward", "reverse")
    power = max(abs(a[s][k]-b[s][k]) for s in sides
                for k in ("hemisphere_W", "collected_W", "unprojected_W"))
    amp = max(abs(a[s]["amplitudes"][k]-v) for s in sides for k, v in b[s]["amplitudes"].items())
    key = (basis, charge)
    if j == 0:
        ref = solve(dict(task="miefocus", **LIGHT, basis=basis, n=[1.5, .01], radius_nm=radius,
                         source="synthetic", max_order=12, matched=True))["result"]
        power = max(power, abs(b["forward"]["collected_W"]-ref["collected_W"]),
                    abs(b["forward"]["hemisphere_W"]-ref["transmitted_W"]),
                    abs(b["reverse"]["hemisphere_W"]-ref["reflected_W"]))
        for side in sides:
            amp = max(amp, abs(b[side]["amplitudes"][key]-complex(*ref["matched"][side]["amplitude"])))
    gap = max(abs(v["balance_W"]) for v in rows)
    residual = min(v[s]["unprojected_W"] for v in rows for s in sides)
    reverse = b["reverse"]
    matched = abs(reverse["amplitudes"][key])
    ok = max(gap, power, -residual) <= 1e-12 and amp <= 1e-8
    if centered:
        ok = ok and matched <= 1e-8 and reverse["hemisphere_W"] > 1e-12
    print(radius, basis, j, focus, "errors W amplitude gap W residual W", power, amp, gap, residual,
          "reverse W and amplitude", reverse["hemisphere_W"], matched, "pass", ok, flush=True)


if __name__ == "__main__":
    for basis in ("radial", "azimuthal"):
        for radius in (60, 142.08):
            trial(radius, basis, 0)
        for j in (1, 3):
            trial(142.08, basis, j)
    trial(142.08, "radial", 3, True)
