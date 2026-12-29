"""Transfer one synthetic design through calibration to system predictions."""
import json
from os_photonics import solve
from robust_dichroic import candidate

base = candidate(500)["stack"]


def batch(cases):
    return [r["result"] for r in solve(cases)]


def deposit(scale):
    return dict(base, layers=[dict(layer, thickness_nm=scale*layer["thickness_nm"])
                              for layer in base["layers"]])


scales = [0.99, 0.995, 1.0, 1.005, 1.01]
stacks = [deposit(s) for s in scales]
truth = stacks[1]
meta = dict(source="synthetic shifted scale", specimen="D500", instrument="shared",
            kind="synthetic")
# An additive +2 nm shift is shared across both instruments' readout paths.
power, phase = batch([
    dict(truth, task="film", wavelength_nm=532, angle_deg=45, polarization="s"),
    dict(task="ellipsometry", stack=truth, reference="ray",
         samples=[dict(wavelength_nm=w, angle_deg=45) for w in (532, 612)])])
samples = []
for sample, split in zip(phase["samples"], ("fit", "holdout")):
    observed = dict(meta, id=split, split=split, reference="ray",
                    psi_deg=sample["psi_deg"], delta_deg=sample["delta_deg"],
                    sigma_psi_deg=0.25, sigma_delta_deg=1.0)
    samples.append(dict(angle_deg=45, wavelength_nm=sample["wavelength_nm"]-2,
                        observation=observed))
case = dict(task="jointfit", candidates=stacks, samples=samples, reference="ray",
            delta_chi2=4, process=[dict(min_nm=50, max_nm=110, allowed=[l["material_id"]])
                                   for l in base["layers"]],
            hypotheses=[dict(id=str(w), source="synthetic",
                             offsets=[dict(instrument="shared", angle_deg=0, wavelength_nm=w)])
                        for w in (0, 1, 2, 3)],
            observations=[dict(meta, id="reflectance", split="fit", value=power["R"],
                               quantity="R", sigma=0.002, samples=[
                                   dict(wavelength_nm=530, angle_deg=45, polarization="s", weight=1)])])
fit = solve(case)["result"]
assert not fit["rejected"] and fit["profile"][1]["fit_chi2"] < 1e-15
assert fit["profile"][1]["hypothesis"] == "2"
# Actual ray wavelengths are independent of the instrument calibration.
rays = [dict(band=band, polarization=p, angle_deg=a, wavelength_nm=w,
             power_W=1e-6, point_m=[0, 0, 0])
        for band, wavelengths in (("pump", [532]), ("signal", range(550, 901, 25)))
        for w in wavelengths for p in ("s", "p") for a in (40, 45, 50)]
systems = batch([dict(task="beam", source="synthetic uniform samples", rays=rays,
                      summary=True, stack=stacks[i]) for i in fit["indices"]])
for i, system in zip(fit["indices"], systems):
    bands = system["bands"]
    assert abs(system["balance_error_W"]) < 1e-14
    print(json.dumps(dict(scale=scales[i], offsets=[
        dict(offset_nm=v["hypothesis"], held_chi2=v["ellipsometry_holdout"])
        for v in fit["scores"] if v["index"] == i and v["fit_chi2"] <= 4],
        pump_leakage=bands["pump"]["transmission_bounds"][0],
        signal_throughput=bands["signal"]["transmission_bounds"][0])))
