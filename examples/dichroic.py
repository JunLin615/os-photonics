"""Synthetic dichroic study. Run after local installation."""
import json
import math

from os_photonics import solve


def evaluate(center_nm, half_angle_deg, na, nw):
    # Quarter-wave optical thickness along z at 45 degrees in air.
    layers = [dict(n=n, thickness_nm=center_nm / (4 * math.sqrt(n*n - 0.5)))
              for n in [2.15, 1.45] * 8]
    rays = []
    for j in range(na):
        angle = 45 + half_angle_deg * (2 * (j + 0.5) / na - 1)
        for pol in ("s", "p"):
            sample = dict(angle_deg=angle, polarization=pol, point_m=[0, 0, 0])
            rays.append(dict(sample, band="pump", wavelength_nm=532, power_W=0.5/na))
            for k in range(nw):
                rays.append(dict(sample, band="signal", power_W=0.5/na/nw,
                                 wavelength_nm=550 + (k+0.5)*350/nw))
    case = dict(task="beam", source="synthetic", stack=dict(substrate_n=1.52,
                layers=layers), rays=rays, summary=True)
    result = solve(case)["result"]
    assert abs(result["balance_error_W"]) < 1e-10
    bands = result["bands"]
    return [bands[b]["transmitted_W"]/bands[b]["incident_W"] for b in ("pump", "signal")]


if __name__ == "__main__":
    for center in (480, 490, 500):
        axial = evaluate(center, 0, 1, 100)
        coarse = evaluate(center, 5, 8, 100)
        fine = evaluate(center, 5, 16, 200)
        print(json.dumps(dict(center_nm=center, axial=axial, coarse=coarse, fine=fine,
                              change=[abs(x-y) for x, y in zip(coarse, fine)])))
        if center == 490:
            assert abs(fine[0] - 0.03611503806829) < 1e-10
            assert abs(fine[1] - 0.7726945498025) < 1e-10
