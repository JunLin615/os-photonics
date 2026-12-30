"""Two-port loss and heating, #1110 comment 8225292054."""
import numpy as np
from os_photonics.shell_pair import response, pair_waves
from os_photonics.vector_shell import solve
from vector_shell import COARSE, FINE, R, N, material
from shell_focus import LIGHT


def trial(j, focus):
    rows = []
    for grid, r, a, polar, az in [(COARSE, 8, 21, 12, 29), (FINE, 12, 33, 18, 43)]:
        beam = dict(**LIGHT, basis="radial", charge=1, focus_nm=focus, radial=r, azimuth=a)
        particle = dict(**grid, radius_nm=R, core=N, shell_index=lambda p: material(p, .003, j))
        rows.append(response(beam=beam, particle=particle, polar=polar, azimuth=az))
    low, high = rows
    pair = np.array([1., .7*np.exp(.63j)])/np.sqrt(1.49)
    direct = solve(**particle, **pair_waves(beam, pair))
    field_error = np.linalg.norm(high["far_nm"]@pair-direct["far_nm"])/np.linalg.norm(direct["far_nm"])
    H, S = high["absorption"], high["S"]
    heat_error = abs(LIGHT["power_W"]*np.vdot(pair, H@pair).real-direct["heat_W"])
    w, v = np.linalg.eigh(S.conj().T@S)
    best = np.linalg.eigvalsh(H)
    at_dark = np.vdot(v[:, 0], H@v[:, 0]).real
    loss = 1-at_dark/best[-1]
    errors = [np.linalg.norm(low[key]-high[key], 2) for key in ("S", "absorption", "uncollected")]
    balance = max(v["balance"] for v in rows)
    reciprocity = max(v["reciprocity"] for v in rows)
    smallest = min(np.linalg.eigvalsh(row[k])[0] for k in ("absorption", "uncollected") for row in rows)
    ok = (max(errors[1:]+[balance, -smallest]) <= 1e-9 and max(errors[0], reciprocity, field_error)
          <= 1e-8 and heat_error <= 1e-12)
    print("j", j, focus, "shifts", *errors, "balance", balance, "reciprocity", reciprocity,
          "minimum", smallest, "held field, W", field_error, heat_error, "resolved", ok)
    print("heat", best, "collected", w, "gaps", np.diff(best)[0], np.diff(w)[0],
          "at minimum collection", at_dark, "relative heat loss", loss, "within 1%", loss <= .01)


if __name__ == "__main__":
    for j in (1, 3):
        for focus in ([25, -12, 40], [0, 0, 0]):
            trial(j, focus)
