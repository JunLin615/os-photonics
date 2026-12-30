"""Angular amplitude reconstruction, #1110 comment 8231749992."""
import json
import sys
import numpy as np

from os_photonics import session
from os_photonics.spherical_layers import standing
from os_photonics.graded_increment import assess, KEYS
from radial_reference import reference
from heat_increment import solutions

ANGLES = [0, 17, 45, 83, 90, 129, 164, 180]


def evaluate(q, frame, sites, final, order, count):
    wave = q["wavelength_nm"]
    k = 2*np.pi/wave
    u, w = np.polynomial.legendre.leggauss(order)
    nodes = np.r_[(u-1)/2, (u+1)/2]
    phi = np.arange(count)*2*np.pi/count
    t = np.r_[nodes, np.cos(np.deg2rad(ANGLES))]
    mu, a = np.meshgrid(t, phi, indexing="ij")
    rho = np.sqrt(1-mu**2)
    rays = np.stack([rho*np.cos(a), rho*np.sin(a), mu], axis=-1)
    theta = np.stack([mu*np.cos(a), mu*np.sin(a), -rho], axis=-1)
    tangent = np.stack([theta, np.cross(rays, theta)], axis=2)
    points = np.array([s["center_nm"] for s in sites])@frame.T
    kernel = np.exp(-1j*k*(rays@points.T))

    def far(moments):
        p = (np.array([s["moment_nm3"] for s in moments])@np.array([1, 1j]))@frame.T
        f = k*k*np.einsum("ijkd,ijd->ijk", tangent, kernel@p)
        return np.fft.fft(f, axis=1)/count

    bg = standing(wavelength_nm=wave, radii_nm=[q["radius_nm"]], indices=[1.5+.01j],
                  order=order, nodes=order, counter=1j, spin=1, irradiance_W_m2=1000,
                  angles_deg=np.r_[np.rad2deg(np.arccos(nodes)), ANGLES])["amplitude"]
    m = np.rint(np.fft.fftfreq(count)*count).astype(int)
    uniform, direct = far(sites), far(final)
    hybrid = direct-uniform
    hybrid[:, 1] += bg[:, ::-1]*np.array([1j, -1])/(k*np.sqrt(2))

    def flux(field):
        # At the poles both tangent components enter the extinction projection.
        s = field[len(nodes):, 1, ::-1]*np.array([-1, -1j])*(k*np.sqrt(2))
        poles = s[[0, -1]]
        projection = (poles[:, 0]+poles[:, 1]*[1, -1])/2
        ext = 4*np.pi*1e-15/k**2*(projection*[1, -1j]).real
        angular = np.sum(abs(field[:len(nodes)])**2, axis=2)
        weights = np.pi*1e-15*np.tile(w, 2)
        power = weights@angular
        halves = (weights*angular.sum(axis=1)).reshape(2, order)
        first = (halves*nodes.reshape(2, order)).sum(axis=1)
        values = [(ext[0]-ext[1]-first.sum())/299792458,
                  (ext.sum()-m@power)/(k*299792458e9), ext.sum()-power.sum(),
                  power[m != 1].sum()]
        return dict(values=values, extinction_W=ext.tolist(), m=m.tolist(),
                    power_W=power.tolist(), hemispheres_W=halves.sum(axis=1).tolist(),
                    first_W=first.tolist(), amplitude=s)

    return [flux(f) for f in (uniform, direct, hybrid)]


def trial(run, record):
    q, old = record["query"], record["result"]
    budgets = {k: q[k] for k in ("resolution", "caps", "relative")}
    for frame, sites, final, row, _ in solutions(run, record):
        levels, targets, amplitudes, direct = [], [], [], []
        for i, (order, count) in enumerate(((12, 33), (16, 49))):
            u, v, y = evaluate(q, frame, sites, final, order, count)
            delta = np.array([u["values"], v["values"]])-np.array(
                [old["uniform"][i], row["direct"]["values"][i]])
            if not np.all(abs(delta) <= [q["resolution"][k] for k in KEYS]):
                raise ArithmeticError(delta)
            y["dft_minus_bessel"] = delta.tolist()
            levels.append(y)
            amplitudes.append(y.pop("amplitude"))
            direct.append(v["amplitude"])
            targets.append(reference(q["wavelength_nm"], q["radius_nm"], row["d"],
                                     order=order, angles_deg=ANGLES)["amplitude"])

        def angular(values):
            shift = max(np.max(abs(a-b)) for a, b in (targets, values))
            err = values[1]-targets[1]
            return dict(shift=shift, error=np.stack([err.real, err.imag], axis=-1).tolist(),
                        passed=bool(shift <= 1e-7 and np.max(abs(err)) <= 1e-4))

        score = assess([y["values"] for y in levels], row["target"],
                       components=(old["uniform"], row["direct"]["values"], old["mie"]),
                       **budgets)
        yield dict(group=record["group"], cells=q["diameter_cells"], radius_nm=q["radius_nm"],
                   wave=q["wavelength_nm"], d=row["d"], levels=levels, angles_deg=ANGLES,
                   original=row["increment"], hybrid=score, direct_angles=angular(direct),
                   hybrid_angles=angular(amplitudes))


if __name__ == "__main__":
    with session() as worker:
        for line in sys.stdin:
            for result in trial(worker, json.loads(line)):
                print(json.dumps(result, allow_nan=False), flush=True)
