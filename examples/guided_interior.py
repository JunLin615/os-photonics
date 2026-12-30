"""Interior thermal and virtual displacement error terms at fixed surface loads."""
import numpy as np
from os_photonics.guided_adjoint import guided_modulation
from os_photonics.guided_trace import trace_modes, trace_budget
from os_photonics.guided_interior import interior_fields, interior_budget
from guided_bridge import A, B, PUMP, F0, L, build, mapped, combine
from guided_patch import problem


def study(n):
    data = build(n)[0]
    weights = mapped(data, B)-mapped(data, A)
    powers, forces = mapped(data, PUMP, True)
    nodes = np.asarray(data["structure"]["nodes_m"])
    front = data["observe"]
    local = {node: j for j, node in enumerate(front)}
    faces = [[local[v] for v in face] for face in data["triangles"]]
    force = np.zeros(len(nodes))
    force[front] = forces[:, 2]
    data.update(opd_weights=weights.tolist(), source="B minus A, rectangular pump")
    rows = guided_modulation(**data, frequencies_Hz=[r*F0 for r in (.985, 1.75, 2.24, 3.07)],
                             field_power_W=powers.tolist())["rows"]
    moments = trace_modes(size_m=[L, L], xy_m=nodes[front, :2], triangles=faces, orders=[144, 144],
                          nodal=np.column_stack((powers, forces[:, 2], weights)))["moments"]

    def split(order):
        m = moments[:order+1, :order+1]
        args = problem(hz, order, B)
        args.pop("orders")
        args["positive_m"] = args.pop("probe_m")
        args["negative_m"] = problem(hz, order, A)["probe_m"]
        surface = trace_budget(**args, moments=m, discrete_m=discrete[:2])
        ref = surface["reference"]
        mapped_m = ref+sum(surface[k] for k in ("pump", "readout", "mixed"))
        params = {k: args[k] for k in ("size_m", "frequency_Hz", "conductivity_W_mK",
                                       "capacity_J_m3K", "E_Pa", "nu", "density_kg_m3", "mass_per_s")}
        t, v = interior_fields(**params, nodes_m=nodes, moments=m[:, :, [0, 2]])
        parts = interior_budget(nodes_m=nodes, tetrahedra=data["structure"]["tetrahedra"],
                                force_z_N=force, E_Pa=args["E_Pa"], nu=args["nu"],
                                alpha_per_K=args["alpha_per_K"], temperature_K=t, adjoint_m_N=v,
                                fields=row["fields"], reference_m=ref[:2], mapped_m=mapped_m[:2])
        np.testing.assert_allclose(parts["total"], discrete-ref, atol=1e-23, rtol=1e-10)
        np.testing.assert_allclose(parts["total"], sum(list(parts.values())[1:]), atol=1e-23, rtol=1e-10)
        return np.array([ref, *parts.values()])

    for row in rows:
        hz = row["frequency_Hz"]
        discrete = combine(row, powers, forces)
        low, high = split(96), split(144)
        change = abs(high-low).max(axis=0)
        ok = change <= .001*abs(high[0])+1e-22
        print(n, hz, "ref, total, mapping, interpolation, temperature, adjoint, mixed", high,
              "changes", change, "resolved", ok)
        yield np.vstack((ok, ok & (abs(high[1:]) <= .05*abs(high[0])+1e-22)))


if __name__ == "__main__":
    for mesh in (4, 8, 12):
        print("counts", mesh, np.sum(list(study(mesh)), axis=0), flush=True)
