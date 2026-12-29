"""Separate bulk index and film witness, then predict a fresh two-ray beam."""
import cmath
import csv
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

from os_photonics import solve
from os_photonics.index_csv import read_index
from os_photonics.spectra import observations, read_spectrum


def bulk(w):
    return cmath.sqrt(1.9 + sum(f/(1-(r/w)**2-1j*g*r/w)
                               for f, r, g in [(0.72, 340, .06), (.04, 650, .1)]))


def transmitted(w, angle, pol):
    # Independent characteristic matrix for a single layer, tangential E.
    sin2 = math.sin(math.radians(angle))**2
    n = bulk(w)
    def admittance(m):
        q = cmath.sqrt(m*m-sin2)
        return q if pol == "s" else m*m/q
    a, b, c = map(admittance, (1, n, 1.5))
    phase = 2*math.pi*121*cmath.sqrt(n*n-sin2)/w
    t = 2*a/((a+c)*cmath.cos(phase)-1j*(b+a*c/b)*cmath.sin(phase))
    return abs(t)**2*c.real/a.real


def inputs(folder):
    path = folder / "index.csv"
    with path.open("w", newline="", encoding="utf8") as f:
        writer = csv.writer(f)
        writer.writerow(["wavelength", "n", "k", "sigma_n", "sigma_k", "split"])
        for w in (460, 490, 520, 570, 600, 630, 710):
            n = bulk(w)
            writer.writerow([w/1000, round(n.real, 6), round(n.imag, 6),
                             .001, .0001, "holdout" if w in (490, 600) else "fit"])
    meta = dict(kind="synthetic", source="two resonances", material_id="deposit",
                instrument="rounded complex index", wavelength_unit="um")
    index = read_index(path, **meta)
    assert index["observations"][0]["wavelength_nm"] == 460
    with path.open("a", encoding="utf8") as f:
        f.write("0.46,1,0,.01,.01,holdout\n")
    try:
        read_index(path, **meta)
    except ValueError:
        pass
    else:
        raise AssertionError("duplicate wavelength crossed the split")
    spectral = []
    for split, points in [("fit", [(480, 15, "s"), (550, 20, "p"), (620, 30, "s")]),
                          ("holdout", [(505, 42, "p"), (590, 52, "s")])]:
        path = folder / (split + ".csv")
        with path.open("w", newline="", encoding="utf8") as f:
            writer = csv.writer(f)
            writer.writerow(["wavelength", "angle_deg", "polarization", "T", "sigma_T"])
            for p in points:
                writer.writerow([*p, transmitted(*p), .001])
        table = read_spectrum(path, kind="synthetic", specimen="witness",
                              source="characteristic matrix", instrument="monochromatic",
                              wavelength_unit="nm", power_unit="fraction")
        spectral.extend(observations(table, split=split, quantity="T"))
    return index, spectral


def study(folder):
    index, spectral = inputs(folder)
    request = dict(index, task="oscfit", epsilon_inf=1.9, max_fit_z=2, max_holdout_z=2,
                   lines=[dict(resonance_nm=340, gamma_over_omega0=.06),
                          dict(resonance_nm=650, gamma_over_omega0=.1)])
    # Start both resonances, damping ratios and background away from truth.
    params = [dict(field="epsilon_inf", range=[1.5, 2.2])]
    for i, bounds in enumerate(([300, 390], [600, 690])):
        params.extend([dict(line=i, field="resonance_nm", range=bounds),
                       dict(line=i, field="gamma_over_omega0", range=[.02, .2])])
    free = dict(request, epsilon_inf=1.86, search=dict(parameters=params),
                lines=[dict(resonance_nm=332, gamma_over_omega0=.065),
                       dict(resonance_nm=645, gamma_over_omega0=.12)])
    varied = solve(free)["result"]
    assert varied["status"] == "accepted"
    assert abs(varied["lines"][0]["resonance_nm"]-340) < .002
    print(json.dumps(dict(resonances=varied["lines"], strengths=varied["strengths"],
                          epsilon_inf=varied["epsilon_inf"], search=varied["search"],
                          holdout_z=varied["holdout_z"])))
    # Symmetric perturbations in independent input errors. Refit thickness
    # for each material perturbation so its covariance enters total power.
    changes = []
    for group, rows, fields in [("index", index["observations"], ("n", "k")),
                                ("film", spectral, ("value",))]:
        for i, row in enumerate(rows):
            if row["split"] != "fit":
                continue
            for field in fields:
                changes.append((group, i, field, row["sigma" if group == "film" else "sigma_"+field]))
    cases = [(request, spectral)]
    for step in (.2, .1):
        for group, i, field, sigma in changes:
            for sign in (-1, 1):
                rows = [dict(r) for r in (index["observations"] if group == "index" else spectral)]
                rows[i][field] += step*sign*sigma
                cases.append((dict(request, observations=rows), spectral) if group == "index"
                             else (request, rows))
    fits = [out["result"] for out in solve([case[0] for case in cases])]
    assert all(f["status"] == "accepted" for f in fits)
    profiles = solve([dict(task="profile", layer=0, intervals=12, tolerance_nm=1e-7,
                           bounds_nm=[100, 140], stack=dict(substrate_n=1.5, layers=[{}]),
                           materials=[dict(id="deposit", n=f["material"])],
                           observations=case[1], delta_chi2=1) for f, case in zip(fits, cases)])
    points = [(532, 47, "s"), (580, 38, "p")]
    rays = [dict(wavelength_nm=w, angle_deg=a, polarization=p, band="probe",
                 power_W=.5, point_m=[0, 0, 0]) for w, a, p in points]
    beams, thicknesses = [], []
    for f, out in zip(fits, profiles):
        result = out["result"]
        i, = result["retained"]
        d = result["minima"][i]["thickness_nm"]
        assert 100 < d < 140
        score = next(r for r in result["scores"] if r["index"] == i)
        assert score["holdout_chi2"] < 1
        thicknesses.append(d)
        layer = dict(n=f["material"], thickness_nm=d)
        beams.append(dict(task="beam", rays=rays, source="synthetic",
                          stack=dict(substrate_n=1.5, layers=[layer])))
    powers = [o["result"]["bands"]["probe"]["transmitted_W"] for o in solve(beams)]
    reference = sum(.5*transmitted(*p) for p in points)
    assert abs(powers[0]-reference) < 1e-5 and abs(thicknesses[0]-121) < .001

    def propagate(values):
        pairs = iter(values[1:])
        estimates = []
        for step in (.2, .1):
            terms = {key: 0.0 for key in ("index", "film")}
            for group, *_ in changes:
                minus, plus = next(pairs), next(pairs)
                terms[group] += ((plus-minus)/(2*step))**2
            estimates.append({key: math.sqrt(v) for key, v in terms.items()})
        for key in estimates[0]:
            assert math.isclose(estimates[0][key], estimates[1][key], rel_tol=.005)
        return dict(estimates[1], total=math.hypot(*estimates[1].values()))

    band = solve(dict(task="bandbound", method="transmission", range_nm=[460, 710],
                      stack=beams[0]["stack"], polarization="p", angle_deg=47))["result"]
    def average(count):
        return sum(transmitted(460+(i+.5)*250/count, 47, "p") for i in range(count))/count
    reference_band = average(2048)
    assert abs(average(1024)-reference_band) < 1e-6
    assert band["status"] == "bounded"
    assert band["mean_T"][0] < reference_band < band["mean_T"][1]
    assert abs(band["midpoint_T"]-reference_band) < .0001
    return dict(mean_T=band["mean_T"], matrix_T=reference_band,
                index_sha256=index["sha256"], thickness_nm=thicknesses[0],
                transmitted_W=powers[0], reference_W=reference,
                sigma_nm=propagate(thicknesses), sigma_W=propagate(powers))


if __name__ == "__main__":
    with TemporaryDirectory() as folder:
        print(json.dumps(study(Path(folder))))
