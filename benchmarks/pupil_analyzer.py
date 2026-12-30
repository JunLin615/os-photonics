"""Synthetic fixed analyzer and pupil holdout, issue #7 comment 8222619544."""
import argparse
from math import exp, log, sqrt, cos, sin, pi
from os_photonics.pupil_analyzer import solve
from os_photonics.pupil_stokes import SharedMonitor

layers = [dict(n=n, thickness_nm=500/(4*sqrt(n*n-.5))) for n in [2.15, 1.45]*8]
design = dict(source="synthetic off-axis lobe", target_nm=532, pilot_nm=600,
              stack=dict(layers=layers, substrate_n=1.52), limit=.04,
              target=[dict(u=[.65,.67], v=[.32,.34], incident_W=1)],
              tiles=[4, 4], angle_panels=16)
assessment = dict(calibration_source="synthetic", weight_error=1/510, chromatic_error=.005)
common = dict(center_nm=5.32, scale=.01, pilot=[.003, .001], target=[.003, .001])
independent = dict(center_nm=.1, scale=.0001, shift=[.0001, .0001])
budget = dict(source="synthetic common scale", common=common, independent=independent,
              fwhm_nm=[.4, .5], spectral_panels=2)
config = dict(source="synthetic detector", kind="synthetic", unit_ratio=[.8, 1.6],
              linear_poisson=True, alpha=.05, simultaneous=True, unsaturated=True, shared_ratio=True)


def frame(name, count, y):
    return dict(id=name, pattern=name, count=round(count*1.2*y)+3, reference_count=count+1,
                signal_dark=dict(count=300, duration_ratio=100),
                reference_dark=dict(count=100, duration_ratio=100), stable_background=True)


def matrix(wavelength, scale, h, pol):
    a, b, c, d = 1, 0, 0, 1
    for layer in layers:
        n = layer["n"]
        q = sqrt(n*n-h)
        y = q if pol == "s" else n*n/q
        phi = 2*pi*q*layer["thickness_nm"]*scale/wavelength
        x, z = cos(phi), sin(phi)
        a, b, c, d = a*x-b*z*y, a*z/y+b*x, c*x+d*z*y, d*x-c*z/y
    air, glass = sqrt(1-h), sqrt(1.52**2-h)
    if pol == "p":
        air, glass = 1/air, 1.52**2/glass
    return 4*air*glass/((air*a+glass*d)**2+(c+air*glass*b)**2)


def reference(q, u, n):
    total = norm = 0.
    for k in range(4*n):
        x = 6*((k+.5)/(4*n)-.5)
        wavelength = 532+x*.45
        weight = exp(-4*log(2)*x*x)
        norm += weight
        for i in range(n):
            for j in range(n):
                a, b = .65+.02*(i+.5)/n, .32+.02*(j+.5)/n
                h = a*a+b*b
                p = (1+(q*(a*a-b*b)+2*u*a*b)/h)/2
                total += weight*((1-p)*matrix(wavelength, 1, h, "s")+p*matrix(wavelength, 1, h, "p"))
    return .95*(total/norm/n/n-.04)


def exposure(state, axis, split):
    f = (1+sum(x*y for x,y in zip(state,axis)))/2
    t, c = round(6+1000*f), round(9+800*(1-f))
    return dict(analyzer_quv=axis, T=[t-1,t+1], C=[c-1,c+1], saturated=False, split=split), f


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--matrix", action="store_true", help="post-hoc alternative spectral calculation")
    matrix_mode = parser.parse_args().matrix
    if matrix_mode:
        budget["transfer_method"] = "matrix"

    names = SharedMonitor(**design).recipe()["codes"]
    frames = [frame("clear", 2000000, 1)]+[frame(name, 1000000, .95) for name in names]
    observation = dict(config, frames=frames)
    analyzer = dict(source="synthetic lab x,y", full_T=[990,1010], full_C=[790,810],
                    dark_T=[5,7], dark_C=[8,10])
    args = dict(design=design, observation=observation, assessment=assessment, budget=budget,
                common_lab_state=True)

    for state in ((-.7,-.5,.3), (.7,.5,-.3), (.2,.1,.8)):
        fit = [exposure(state, axis, "fit")[0] for axis in ([.6,.8,0],[0,0,1])]
        held, true = exposure(state, [.8,-.6,0], "holdout")
        report = solve(**args, analyzer=dict(analyzer, readings=fit+[held]))
        bad = dict(held, T=[t+100 for t in held["T"]])
        negative = solve(**args, analyzer=dict(analyzer, readings=fit+[bad]))
        result = report["analyzer"]["audit"]
        share = result["holdout"][0]["share"]
        coarse, fine = [reference(*state[:2], n) for n in (5,10)]
        print(state, share, true, coarse, fine, result["status"], negative["status"])
        for method in ("box","joint"):
            row = report[method]["budget"]["shared_all"]
            print(method, row)
            assert row["residual_W"][0] <= fine <= row["residual_W"][1]
            assert report[method] == negative[method]
        assert negative["status"] == "holdout_mismatch"
        assert share == negative["analyzer"]["audit"]["holdout"][0]["share"]
        assert result["status"] == "not_excluded" and share[0] <= true <= share[1]
        expected = "above" if matrix_mode else "unresolved"
        assert report["status"] == (expected if state[0] == .7 else "below")
        assert report["box"]["status"] == ("below" if state[0] < 0 else "unresolved")
