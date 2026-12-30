"""Index derivatives of the self-consistent voxel force. #1110 comment 8230113712."""
import json
import numpy as np
from os_photonics import session
from os_photonics.pair_recoil import integrate
from graded_spatial import prepare, geometry, SHIFT
from graded_recoil import read


def trial(worker, n, corrected):
    axis = [1, 2, 3]
    frame, ref, _, sphere, _, sites, p, _, _, vol = prepare(worker, n, .001, axis, [2, -1, 0])
    points = p@frame.T
    if corrected:
        sphere.update(linear_correction=True, radial_correction=True,
                      harmonic_correction=True, cubic_correction=True)
    case = dict(geometry(n), sphere=sphere, direction=frame[2].tolist(), rtol=1e-12,
                polarization=(frame[:2].T/np.sqrt(2)).tolist())
    base = np.array([complex(*s["n"]) for s in sphere["site_indices"]])
    args = dict(points_nm=points, wavelength_nm=532, irradiance_W_m2=1000, counter=1j, spin=1)

    def moments(values):
        return 4*np.pi*((np.asarray(values)@np.array([1, 1j]))@frame.T)

    def run(index, **kw):
        updates = [dict(ijk=s["ijk"], n=[v.real, v.imag]) for s, v in zip(sites, index)]
        out = worker(dict(case, sphere=dict(sphere, site_indices=updates), **kw))["result"]
        if out["status"] != "converged":
            raise ArithmeticError(out["status"])
        np.testing.assert_array_equal(p, [s["center_nm"] for s in out["moments"]])
        density = moments([s["moment_nm3"] for s in out["moments"]])
        value = integrate(**args, polarization_nm3=density, axial_gradient=True)
        force = value["force_N"][2]
        if abs(force-read(points, density, 1)[0][0]) > SHIFT[0]:
            raise ArithmeticError("angular shift")
        return force, value["gradient_N_nm3"], out

    initial, g, _ = run(base)
    change = (points[:, 0]+1j*points[:, 1])/sphere["radius_nm"]
    slopes = [dict(ijk=s["ijk"], dn=[v.real, v.imag]) for s, v in zip(sites, change)]
    rows = [dict(ijk=s["ijk"], gradient=np.column_stack([v.real, v.imag]).tolist())
            for s, v in zip(sites, g@frame)]
    _, _, out = run(base, index_gradient=rows, index_series=dict(order=1, slopes=slopes))
    adjoint, series = out["index_gradient"], out["index_series"]
    if adjoint["status"] != "converged" or series["status"] != "converged":
        raise ArithmeticError("unresolved sensitivity")
    dr, di = np.array([[v["d_real"], v["d_imag"]] for v in adjoint["sites"]]).T
    derivative = dr@change.real+di@change.imag
    tangent = np.vdot(g, moments(series["terms"][0]["moment_nm3"])).real
    central = [(run(base+h*change)[0]-run(base-h*change)[0])/(2*h) for h in (1e-5, 5e-6)]
    direction = -np.sign(initial)*np.sign(dr)
    probes = []
    for h in (1e-4, 1e-3):
        force = run(base+h*direction)[0]
        probes.append(dict(step=h, predicted_N=h*(dr@direction), change_N=force-initial,
                           force_N=force, reversed=bool(force*initial < 0 and
                                                        min(abs(force), abs(initial)) > SHIFT[0])))
    return dict(n=n, corrected=corrected, force_N=initial, ref_N=ref[0],
                derivative_N=derivative, tangent_N=tangent, central_N=central, probes=probes,
                direction=direction.astype(int).tolist(),
                passed=bool(max(abs(x-derivative) for x in central+[tangent])
                            <= max(1e-29, 1e-5*abs(derivative))))


if __name__ == "__main__":
    with session() as worker:
        for n in (6, 7, 8):
            for corrected in (False, True):
                print(json.dumps(trial(worker, n, corrected), allow_nan=False), flush=True)
