"""Equivalent surface-density bridge with retained pump/probe interactions."""
import numpy as np
from os_photonics.guided_trace import trace_modes, trace_budget
from os_photonics.guided_adjoint import guided_modulation
from guided_bridge import A, B, PUMP, L, build, mapped, DRIVES, combine
from guided_patch import problem


def study(n):
    data = build(n)[0]
    weights = mapped(data, B)-mapped(data, A)
    powers, forces = mapped(data, PUMP, True)
    xy = np.asarray(data["structure"]["nodes_m"])[data["observe"], :2].tolist()
    local = {node: j for j, node in enumerate(data["observe"])}
    faces = [[local[v] for v in face] for face in data["triangles"]]
    data.update(opd_weights=weights.tolist(), source="B minus A, rectangular pump")
    rows = guided_modulation(**data, frequencies_Hz=DRIVES)["rows"]
    for lumped in (False, True):
        mapped_fields = trace_modes(size_m=[L, L], xy_m=xy, triangles=faces, orders=[144, 144],
                                    nodal=np.column_stack((powers, forces[:, 2], weights)), lumped=lumped)
        moments = mapped_fields["moments"]
        print(n, lumped, "min", mapped_fields["density"].min(axis=0),
              "residual", abs(mapped_fields["residual"]).sum(axis=0))
        resolved, passed = [], []
        for row in rows:
            hz = row["frequency_Hz"]
            args = problem(hz, 0, B)
            args.pop("orders")
            args["positive_m"] = args.pop("probe_m")
            args["negative_m"] = problem(hz, 0, A)["probe_m"]
            args["discrete_m"] = combine(row, powers, forces)[:2]
            a, b = [trace_budget(**args, moments=moments[:k, :k]) for k in (97, 145)]
            change = abs(np.array(list(a.values()))-np.array(list(b.values())))
            ok = (change <= .001*abs(b["reference"])+1e-22).all(axis=0)
            errors = np.array(list(b.values())[1:])
            print(hz, "resolved", ok, "terms m", b, "largest change", change.max(axis=0))
            resolved.append(ok)
            passed.append(ok & (abs(errors) <= .05*abs(b["reference"])+1e-22))
        print("counts", n, lumped, np.sum(resolved, axis=0), np.sum(passed, axis=0), flush=True)


if __name__ == "__main__":
    for size in (4, 8, 12):
        study(size)
