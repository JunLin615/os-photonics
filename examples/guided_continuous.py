"""Synthetic continuous source recovery from full-face cell thermometry."""
import numpy as np
from os_photonics.guided_continuous import continuous_depth, depth_witnesses
from os_photonics.guided_cap import cap_response
from guided_feedback import case


def study():
    thermal = case(8, .2)["thermal"]
    # Uniform DC and capped AC imply nonnegative local generation.
    assert .004*1.25 <= .005
    assert 300.+.010/1e-8*(1.1e-6+101e-9/1.5) < 320.
    hz = [.1*float(np.sqrt(1e3))/4e-4, 1.75*float(np.sqrt(1e3))/4e-4]

    def read(f, p):
        w = 2*np.pi*f
        r = cap_response(**thermal["cap"], support_argument=1e-4*np.sqrt(1j*w*1e4),
                         support_resistance=1e-6, lateral_per_m2=0., omega=w,
                         slices=8, source_fractions=p.tolist())
        return .004/1e-8*np.array(list(r["slices_m2K_W"]))

    for label, outer, depth in (("front", .625, .4375), ("back", .375, .5625),
                                ("uniform", .5, .5), ("cos", .5+.25/np.pi, .5-.5/np.pi**2)):
        def data(n):
            if label == "cos":
                x = np.linspace(0., 1., n+1)
                p = np.diff(x+.25*np.sin(np.pi*x)/np.pi)
            else:
                p = np.array([outer, 1-outer])
            return np.array([read(f, p) for f in hz])
        y = data(2048)
        drift = abs(y-data(1024)).max()
        print(label, "drift", drift)
        assert drift < 1e-7
        for eps in (1e-5, 1e-3):
            for n in (8, 16, 32):
                args = dict(source="synthetic", thermal=thermal, peak_W=.004, frequencies_Hz=hz,
                            observed_K=y, error_K=np.full(y.shape, eps), density_cap=1.25, segments=n, tangents=8)
                r = continuous_depth(**args)
                print(label, eps, n, r)
                inner = depth_witnesses(**{k:v for k,v in args.items() if k != "tangents"}, reserve=.001)
                print("inner", inner["status"])
                flags = []
                for name, value, gate in (("outer_half", outer, .1), ("depth", depth, .05)):
                    if r["status"] != "outer":
                        flags.append(False)
                        continue
                    lo, hi = r[name]["interval"]
                    assert lo-1e-8 <= value <= hi+1e-8
                    flags.append(hi-lo <= gate)
                    if name in inner:
                        a, b = inner[name]["interval"]
                        assert lo-1e-8 <= a <= b <= hi+1e-8
                        print(name, "witness width", b-a, "exceeds", b-a > gate, "gap", a-lo, hi-b)
                        for row in inner[name]["witnesses"]:
                            values = np.array([read(f, np.array(row["fractions"])) for f in hz])
                            assert np.maximum(abs((values-y).real), abs((values-y).imag)).max() <= eps
                if label == "uniform":
                    assert continuous_depth(**dict(args, observed_K=y+1.))["status"] == "incompatible"
                yield flags


if __name__ == "__main__":
    print("counts", np.array(list(study())).reshape(4, 2, 3, 2).sum(axis=0))
