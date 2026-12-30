"""Thermal, mechanical and joint seven-mode bounds from nodal power alone."""
import numpy as np
from os_photonics.guided_envelope import load_bounds
from os_photonics.guided_band import continuous_band
from os_photonics.guided_positive import positive_moments, positive_trace
from guided_band import BAND, analytical
from guided_patch import HEAT, FORCE, F0, A, B, L, PUMP, problem
from guided_bridge import mapped, build


def objective(hz):
    k = np.array(BAND)[:, :2]*np.pi
    def probe(rect):
        u, v = np.array(rect).T
        return np.prod(np.cos(k*(u+v)/2)*np.sinc(k*(v-u)/(2*np.pi)), axis=1)
    case = problem(hz, 2, B)
    for key in ("orders", "pump_m", "probe_m", "heat_W", "force_N"):
        case.pop(key)
    paths = continuous_band(**case, modes=BAND, power_W=[1.]*7, force_N=[FORCE/HEAT]*7,
                            readout=(probe(B)-probe(A)).tolist())["paths_m"]
    return np.vstack([paths.T, paths.sum(axis=1)])


def study(n):
    data = build(n)[0]
    b, _ = mapped(data, PUMP, True)
    nodes = data["observe"]
    local = {node: j for j, node in enumerate(nodes)}
    geometry = dict(size_m=[L]*2, xy_m=np.array(data["structure"]["nodes_m"])[nodes, :2],
                    triangles=[[local[i] for i in face] for face in data["triangles"]])
    modes = [(i, j) for i, j, _ in BAND]
    controls = []
    for fraction in (1., .5):
        row = positive_trace(**geometry, nodal=b, fraction=fraction)
        m = positive_moments(size_m=[L]*2, cells_m=row["cells_m"], total=row["total"], orders=[2, 2])
        controls.append([m[i, j] for i, j in modes])
    for ratio in (.985, 1.75, 2.24, 3.07):
        hz = F0*ratio
        a = objective(hz)
        ref = analytical(hz)["sum_m"]
        truth = np.column_stack((np.append(ref, ref.sum()), a @ np.asarray(controls).T))
        earlier = None
        for d in (4, 8, 16):
            rows = load_bounds(**geometry, power_W=b, modes=modes, response_m_W=np.vstack([a.real, a.imag]),
                               divisions=d)
            low, high = np.array([r["interval_m"] for r in rows]).T
            lo, hi = np.array([[r[k]["value_m"] for k in ("minimum", "maximum")] for r in rows]).T
            check = np.vstack([truth.real, truth.imag])
            assert ((low[:, None]-1e-22 <= check) & (check <= high[:, None]+1e-22)).all()
            if earlier is not None:
                assert (hi-lo >= earlier-1e-22).all()
            earlier = hi-lo
            diameter = np.hypot(*(high-low).reshape(2, 3))
            print(n, ratio, d, "outer", diameter, "grid", np.hypot(*(hi-lo).reshape(2, 3)),
                  "max slack", max(max(lo-low), max(high-hi)))
        yield diameter <= .05*abs(truth[:, 0])+1e-22


if __name__ == "__main__":
    for n in (4, 8, 12):
        print("counts", n, np.sum(list(study(n)), axis=0), flush=True)
