"""Fixed #1110 study 8231708440. Input is matched_increment.py JSONL."""
import json
import sys
import numpy as np

from os_photonics import session
from os_photonics.graded_interior import electric
from os_photonics.graded_increment import assess, KEYS
from os_photonics.heat_increment import split
from os_photonics.radial_sampling import directions
from os_photonics.cylindrical_recoil import circular_flux


def solutions(run, record):
    q, previous = record["query"], record["result"]
    wave, radius = q["wavelength_nm"], q["radius_nm"]
    z, x = [v/np.linalg.norm(v) for v in (q["axis"], q["transverse"])]
    frame = np.stack((x, np.cross(z, x), z))
    sphere = dict(radius_nm=radius, diameter_cells=q["diameter_cells"], n=[1.5, .01],
                  match_sixth=True, linear_correction=True, radial_correction=True,
                  harmonic_correction=True, cubic_correction=True)
    case = dict(task="voxeliter", sphere=sphere, direction=z.tolist(), wavelength_nm=wave,
                polarization=(frame[:2].T/np.sqrt(2)).tolist(), force_irradiance_W_m2=1000,
                counter=dict(amplitude=[0, 1]), max_cells=512, pair_cache_bytes=1048576,
                rtol=1e-12)

    def solve():
        out = run(case)["result"]
        if out["status"] != "converged":
            raise ArithmeticError(out["status"])
        return out["moments"]

    sites = solve()
    points = np.array([s["center_nm"] for s in sites])
    volumes = np.array([s["material_volume_nm3"] for s in sites])
    profiles = directions(sites_nm=points, volumes_nm3=volumes, radius_nm=radius)
    mean = 1.5+.01j

    for row in previous["rows"]:
        d = row["d"]
        fitted = mean+d*profiles["matched"]
        sphere["site_indices"] = [dict(ijk=s["ijk"], n=[n.real, n.imag])
                                  for s, n in zip(sites, fitted)]
        final_sites = solve()
        for key in ("center_nm", "material_volume_nm3", "ijk"):
            np.testing.assert_array_equal([s[key] for s in sites], [s[key] for s in final_sites])
        yield frame, sites, final_sites, row, profiles


def trial(run, record):
    q, previous = record["query"], record["result"]
    wave, radius = q["wavelength_nm"], q["radius_nm"]
    omega = 2*np.pi*299792458e9/wave
    mean = 1.5+.01j

    def exact(d, order):
        return electric(points_nm=points@frame.T, wavelength_nm=wave, radius_nm=radius,
                        core=mean-17*d/32, edge=mean+15*d/32, counter=1j, order=order,
                        jones=np.array([1, 1j])/np.sqrt(2))@frame

    def flux(s, order):
        f = circular_flux(moments=s, wavelength_nm=wave, direction=z, transverse=x,
                          spin=1, counter=1j, irradiance_W_m2=1000, nodes=order, cutoff=order)
        return np.array([f[k] for k in KEYS]), (1-np.array(f["m"]))@f["power_W"]/omega

    orders = previous["orders"]
    mie = np.array(previous["mie"])
    budgets = {k: q[k] for k in ("resolution", "caps", "relative")}
    for irow, (frame, sites, final_sites, row, profiles) in enumerate(solutions(run, record)):
        if irow == 0:
            z, x = frame[2], frame[0]
            points = np.array([s["center_nm"] for s in sites])
            volumes = np.array([s["material_volume_nm3"] for s in sites])
            initial = np.array([s["material_field"] for s in sites])@np.array([1, 1j])
            base = [exact(0, l) for l in orders]
            uniform = [flux(sites, l) for l in orders]
        d = row["d"]
        fitted = mean+d*profiles["matched"]
        final = np.array([s["material_field"] for s in final_sites])@np.array([1, 1j])
        levels, replaced = [], []
        target = np.array(row["target"])
        for i, order in enumerate(orders):
            terms = split(volumes_nm3=volumes, wavelength_nm=wave, irradiance_W_m2=1000,
                          continuum_delta_W=target[i, 2]-mie[i, 2], uniform_index=mean,
                          point_indices=mean+d*profiles["point"], fitted_indices=fitted,
                          exact_base=base[i], exact_final=exact(d, order),
                          solved_base=initial, solved_final=final)
            direct, mode = flux(final_sites, order)
            raw, mode0 = uniform[i]
            estimate = mie[i]+(direct-raw)
            estimate[3] = direct[3]
            np.testing.assert_allclose(estimate, row["increment"]["values"][i],
                                       rtol=1e-10, atol=0)
            delta = estimate-target[i]
            net = sum(terms.values())
            closure = [delta[2]-net, delta[1]-(net/omega+mode-mode0)]
            if not np.all(np.abs(closure) <= [1e-18, 1e-33]):
                raise ArithmeticError(closure)
            levels.append(dict(terms=terms, mode_delta_Nm=mode-mode0, closure_W_Nm=closure))
            replaced.append([estimate[0], target[i, 1]+mode-mode0, target[i, 2], estimate[3]])
        shifts = np.diff([list(t["terms"].values()) for t in levels], axis=0)[0]
        control = assess(replaced, target, components=(mie, previous["uniform"],
                         row["direct"]["values"], row["increment"]["values"]), **budgets)
        yield dict(group=record["group"], cells=q["diameter_cells"], radius_nm=radius,
                   wavelength_nm=wave, d=d, target=row["target"], original=row["increment"],
                   levels=levels, term_shift_W=shifts.tolist(), control=control)


if __name__ == "__main__":
    with session() as worker:
        for line in sys.stdin:
            for result in trial(worker, json.loads(line)):
                print(json.dumps(result, allow_nan=False), flush=True)
