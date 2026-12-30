"""Nodal-load prior including all lateral and through-depth orders."""
import numpy as np
from os_photonics.guided_density import density_range
from os_photonics.guided_positive import positive_trace
from guided_patch import F0, A, B, L, PUMP, HEAT, FORCE, problem
from guided_bridge import build, mapped
from guided_tail import differential


def study(n):
    data = build(n)[0]
    b, _ = mapped(data, PUMP, True)
    nodes = data["observe"]
    local = {node: j for j, node in enumerate(nodes)}
    geometry = dict(xy_m=np.array(data["structure"]["nodes_m"])[nodes, :2],
                    triangles=[[local[i] for i in face] for face in data["triangles"]])
    base = HEAT/(L**2*np.prod([v-u for u,v in PUMP]))
    for fraction in (1., .5):
        control = positive_trace(**geometry, size_m=[L]*2, nodal=b, fraction=fraction)
        print(n, fraction, "peak ratio", max(control["density"])/base)
        assert max(control["density"]) > 2*base
    for ratio in (.985, 1.75, 2.24, 3.07):
        hz = ratio*F0
        ref, tail = differential(hz, 256)
        passed = []
        for order in (48, 96):
            args = problem(hz, order, B)
            for key in ("heat_W", "force_N", "pump_m"):
                args.pop(key)
            args["positive_m"] = args.pop("probe_m")
            args["negative_m"] = problem(hz, order, A)["probe_m"]
            for factor in (1., 2.):
                r = density_range(**geometry, **args, power_W=b, force_N_W=FORCE/HEAT,
                                  peak_W_m2=float(factor*base))
                assert r["status"] == "bounded"
                print(n, ratio, order, factor, "mapping", r["mapping_m"], "tail", r["tail_m"],
                      "reference change", abs(ref-r["center_m"]), flush=True)
                assert (abs(ref-r["center_m"])+tail <= r["radius_m"]).all()
                passed.append(2*r["radius_m"] <= .05*np.maximum(0., abs(ref)-tail)+1e-22)
        yield passed


if __name__ == "__main__":
    for n in (4, 8, 12):
        print("counts", n, np.sum(list(study(n)), axis=0))
