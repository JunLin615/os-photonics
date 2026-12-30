"""Rotated loss and index components. #1110 comment 8226122393."""
import json
import numpy as np
from os_photonics import session
from os_photonics.shell_profile import perturbation, response
from os_photonics.vector_shell import solve
from shell_mixed import study
from graded_contrast import uniform
from graded_spatial import prepare
from shell_probe import geometries
from vector_shell import BASE, FINE, N

CASES = dict(A=[(1, 17, 1), (3, -23, .8j)], B=[(1, 17, 1), (1, 107, -.8j)],
             C=[(2, 31, 1), (3, 5, .7+.6j)])


def geometry(worker):
    yield from geometries(worker)
    axis = [2, 3, 5]
    for n in (6, 7, 8):
        frame, _, _, sphere, run, sites, p, _, _, vol = prepare(worker, n, 0, axis, [3, -2, 0])
        yield axis, n, frame, sphere, run, sites, p, vol


def trial(worker, sources, bg, label, terms, contrasts=(-.003, .003)):
    def index(p, d, _):
        return N+d*perturbation(p, terms)

    def slopes(count, r=10, u=12, a=21):
        return response(terms=terms, **BASE, radial=r, polar=u, azimuth=a, outgoing=count)

    orders = {}
    for count in bg:
        m, _, _, _, f = slopes(count)
        if not np.max(abs(f-slopes(count, 8, 10, 17)[-1]))*2*np.pi/532 <= 1e-7:
            raise ArithmeticError("unresolved reciprocal gradient")
        phi = 2*np.pi*np.arange(2*count+1)/(2*count+1)
        orders[count] = {label: np.einsum("amp,tm->atp", f, np.exp(1j*np.outer(phi, m)))}

    m, _, w, parts, field = slopes(FINE["polar"])
    far = solve(**BASE, **FINE, irradiance_W_m2=1000, expansion=1,
                shell_index=lambda p: index(p, .003, label))["far_nm"]
    actual = np.fft.fft(far, axis=1)[:, m]/(far.shape[1]*.003)

    def power(f):
        return w@np.sum(abs(f)**2, axis=-1)

    relative = np.sqrt(power(actual-field).sum()/power(field).sum())
    if not relative <= 1e-4:
        raise ArithmeticError("reciprocity check failed")
    incoherent = sum(power(v) for v in parts)
    coherent = power(field)
    for row in study(worker, sources, bg, 1, label, custom=(index, orders), contrasts=contrasts):
        yield dict(**row, slope_relative=relative, m=m.tolist(),
                   coherent_nm2=coherent.tolist(), incoherent_nm2=incoherent.tolist())


if __name__ == "__main__":
    with session() as worker:
        bg = {i: uniform(worker, i) for i in (12, 20)}
        sources = list(geometry(worker))
        for label, terms in CASES.items():
            for case in trial(worker, sources, bg, label, terms):
                print(json.dumps(case, allow_nan=False), flush=True)
