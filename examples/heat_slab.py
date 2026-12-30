"""Layer averages on unseen depths. #7 registration 8230557932."""
import numpy as np
from heat_support import run, L, BATH, K, physics
from os_photonics.thermal_slab import observe

SLABS = np.array([[.30, .44], [.43, .57], [.56, .70]])
ORDERS = (4, 16, 64)


def layers(points_m, power_W, width=0., orders=()):
    return observe(depth_m=np.asarray(points_m)[:, 2]+L/2, power_W=power_W, widths_m=width,
                   height_m=L, area_m2=L**2, conductivity_W_mK=K, slabs_m=SLABS*L,
                   orders=orders)


def contrast(values, bound=False):
    return np.r_[values, values[0]+(1 if bound else -1)*values[2]]


def audit(grid, centers, widths, p, sources):
    low, ref = [contrast(layers(**s)["rise_K"]) for s in sources]
    n = grid["shape"][0]
    step = L/n
    layer = p.reshape(n, -1).sum(axis=1)
    axial = (np.arange(n)+.5)/n
    # A sheet of power heats all layers above it by the same amount.
    fv = np.minimum.outer(axial, axial)@layer/(K*L)
    overlap = np.maximum(0, np.minimum(axial+.5/n, SLABS[:, 1:])
                         -np.maximum(axial-.5/n, SLABS[:, :1]))/np.diff(SLABS, axis=1)
    exact = layers(centers, p, 0. if widths is None else step, ORDERS)
    v = dict(source=contrast(exact["rise_K"]), discrete=contrast(overlap@fv))
    for name, bath in (("original", BATH), ("shifted", 1.)):
        case = dict(grid, faces={"z-": dict(temperature_K=bath)},
                    generation_W_m3=(p/step**3).tolist())
        state = physics(dict(kind="thermal", grid=case))
        rise = np.array(state["temperature_K"])-bath
        v[name] = contrast(overlap@rise.reshape(n, -1).mean(axis=1))
    series = {}
    for m in ORDERS:
        val = contrast(exact["series_K"][m])
        err = val-v["source"]
        tail = contrast(exact["tail_K"][m], True)
        series[m] = dict(error_K=err.tolist(), tail_K=tail.tolist(),
                         excess_K=np.maximum(0, abs(err)-tail).tolist())
        v["series_"+str(m)] = val
    valid = (abs(ref) > 1e-12) & (abs(low-ref) <= 1e-4*abs(ref))
    return dict(slabs=SLABS.tolist(), reference_K=ref.tolist(), refinement_K=(low-ref).tolist(),
                valid=valid.tolist(), values_K={k: a.tolist() for k, a in v.items()}, series=series,
                passed={k: (valid & (abs(a-ref) <= .01*abs(ref))).tolist() for k, a in v.items()})


if __name__ == "__main__":
    run(audit)
