"""Generate synthetic input by independent radial integration and check installed predictions."""
import json
from pathlib import Path
import sys

from radial_prediction import independent, physical, GEOMETRY, np
from os_photonics.slit_replay import replay


def pair(z):
    return [float(z.real),float(z.imag)]


def study(waves):
    x = np.asarray(json.loads(Path(__file__).with_name("radial_prediction.json").read_text()))
    radius,index,gain,offset = physical(x)
    if x.shape != (6,) or max(abs(x)) > 1:
        raise ValueError("invalid frozen candidate")
    rows = []
    for wave in waves:
        truth = iter(independent(wave,np.zeros(6),.001))
        start = len(rows)
        for counter,angles in GEOMETRY:
            samples = [dict(angle_deg=t,S1=pair(next(truth)),S2=pair(next(truth))) for t in angles]
            rows.append(dict(id=f"{wave}/{counter}", split="fit" if wave==532 else "holdout",
                             wavelength_nm=wave, counter=pair(counter), drift_deg=0, samples=samples))
        rows[start]["force_N"] = float(next(truth).real)
    return dict(source="synthetic DOP853 + 16-node slit, fixed uniform candidate",
                layers=[dict(outer_nm=radius/2,n=pair(index)),dict(outer_nm=radius,n=pair(index))],
                steps=256,max_order=12,force_irradiance_W_m2=1000,slit_half_deg=.5,
                gain=pair(gain),gain_center=[1,0],gain_error=.001,offset_deg=offset,
                offset_limit_deg=.1,drift_limit_deg=0,amplitude_error=.0001,force_error_N=3e-22,
                amplitude_margin=1e-7,force_margin_N=1e-28,exposures=rows)


def check(waves):
    request = study(waves)
    target = dict(request,gain=[1,0],offset_deg=0,
                  layers=[dict(outer_nm=71.04,n=[1.5-.001*17/32,.01]),
                          dict(outer_nm=142.08,n=[1.5-.001*17/32,.01],outer_n=[1.5+.001*15/32,.01])])
    truth = replay(**target)["exposures"]
    results = replay(**request)["exposures"]
    x = np.asarray(json.loads(Path(__file__).with_name("radial_prediction.json").read_text()))
    for i,wave in enumerate(waves):
        def fields(rows):
            return [sample[k] for row in rows[2*i:2*i+2] for sample in row["samples"] for k in ("S1","S2")]
        ref = independent(wave,x,0)
        amp = max(max(v["error"] for v in fields(truth)),
                  max(abs(complex(*v["predicted"])-r) for v,r in zip(fields(results),ref[:-1])))
        force = max(truth[2*i]["force_N"]["error"],abs(results[2*i]["predicted_force_N"]-ref[-1]))
        if not (amp <= 1e-7 and force <= 1e-28):
            raise ArithmeticError(f"{wave} unresolved {amp} {force}")
        values = fields(results)
        print(wave, "solver differences",amp,force,"within",sum(v["within"] for v in values),
              "with margin",sum(v["status"]=="within" for v in values),
              "unresolved",sum(v["status"]=="unresolved" for v in values),
              "max",max(v["error"] for v in values),"force",results[2*i]["force_N"])


if __name__ == "__main__":
    if sys.argv[1:]==["--example"]:
        print(json.dumps(study([532,488]),indent=2))
    else:
        check([532,488,405,594,780])
