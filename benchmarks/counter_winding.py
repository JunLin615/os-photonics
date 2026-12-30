"""Two winding factors in one field series. #1110 comment 8227362528."""
import json
import numpy as np
from os_photonics.vector_shell import solve
from os_photonics.shell_windings import response
from vector_shell import BASE, COARSE, FINE, N, values
from graded_spatial import CAP, SHIFT
from shell_rotation import difference


def model(pair, weights, settings, expansion=None):
    def index(p):
        r = np.linalg.norm(p, axis=-1)
        terms = [(p[..., 0]+1j*np.sign(j)*p[..., 1])**abs(j)
                 *np.exp(-1j*j*np.deg2rad(17)) for j in pair]
        return N+.003*(2*r-1)*sum(c*v for c, v in zip(weights, terms))

    return solve(**BASE, **settings, irradiance_W_m2=1000, shell_index=index, expansion=expansion)


def channels(row, mode):
    order = max(row["m"])
    m = np.concatenate([np.arange(-l, l+1) for l in range(1, order+1)])
    v = np.array([row["radiation"][key][m == mode] for key in ("U_nm", "V_nm")])
    return np.pad(v, ((0, 0), (0, FINE["order"]-order)))


def trial(pair):
    grids = (COARSE, FINE)
    models = [model(pair, (1, 1), g, 6)["series"] for g in grids]
    for weights in ((1, .1j), (.5-.5j, 1+.3j), (1.6, .6), (0, 1)):
        low, ref = [model(pair, weights, g) for g in grids]
        shift = difference(low, ref)
        modes = {1+j*k for j, c in zip(pair, weights) if c and j for k in (1, 2, 3)}
        results = {}
        for label, degree in (("common", 6), ("linear", 1), ("fourth", 4), ("sixth", 6)):
            factors = (weights[0],)*2 if label == "common" else weights
            a, b = [response(series=s, windings=pair, weights=factors, degree=degree) for s in models]
            sensitivity = np.maximum(shift, difference(a, b))
            resolved = np.all(sensitivity <= SHIFT) and all(
                abs(t["net_W"]-t["heat_W"]) <= SHIFT[2] for t in (low, ref))
            delta = difference(b, ref)
            other = ref["m"] != 1
            total = ref["power_W"][other].sum()
            ratio = abs(b["power_W"][other]-ref["power_W"][other]).sum()/total if total > SHIFT[3] else None
            signals = np.minimum(abs(values(b)), abs(values(ref)))
            resolved = resolved and np.all(signals > SHIFT[:3]) and ratio is not None
            axis = abs(values(b)-values(ref)) <= .05*abs(values(ref))
            ok = resolved and np.all(axis) and np.all(delta <= CAP) and ratio <= .05
            details = []
            for mode in sorted(modes):
                actual = channels(ref, mode)
                scale = np.linalg.norm(actual)
                if not scale > 0:
                    raise ArithmeticError("zero reference coefficient")
                error = np.linalg.norm(channels(b, mode)-actual)/scale
                variation = np.linalg.norm(channels(low, mode)-actual)/scale
                details.append(dict(m=mode, relative=error, shift=variation,
                                    passed=bool(variation <= .005 and error <= .05)))
            results[label] = dict(resolved=bool(resolved), passed=bool(ok), error=delta.tolist(),
                                  shift=sensitivity.tolist(), other_relative=ratio, modes=details,
                                  force_N=b["force_N"].tolist(), torque_Nm=b["torque_vector_Nm"].tolist(),
                                  net_W=b["net_W"])
        yield dict(pair=pair, weights=[[z.real, z.imag] for z in weights], results=results,
                   ref_shift=shift.tolist(), ref=values(ref).tolist())


if __name__ == "__main__":
    for pair in ((1, -1), (1, -2), (1, 0)):
        for row in trial(pair):
            print(json.dumps(row, allow_nan=False), flush=True)
