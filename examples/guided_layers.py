"""Frozen thickness redistribution trial for a uniform guided readout."""
import json
from os_physics import solve
from os_photonics.guided_layers import redistribute_depth
from os_photonics.guided_adjoint import guided_modulation
from guided_inertia import RHO, DAMPING, F0
from guided_modulation import model, L
from guided_modes import integrate


def layered(n, kind):
    mesh = solve(dict(kind="mesh", frame="bench", size_m=[L]*3, shape=[4, 4, n], mirror_axes="xy"))
    nodes, cells = mesh["nodes_m"], mesh["tetrahedra"]
    top, bath = mesh["node_sets"]["z-"], mesh["node_sets"]["z+"]
    data = model(4)
    assert top == data["observe"] and mesh["faces"]["z-"] == data["triangles"]
    solid = data["structure"]
    fixed = [3*i+j for i in range(len(nodes)) for j in (0, 1)]+[3*i+2 for i in bath]
    levels = sorted(set(p[2] for p in nodes))
    transforms = dict(uniform=lambda t: t, front=lambda t: t**1.5, rear=lambda t: 1-(1-t)**1.5)
    depths = [levels[0]]+[L*transforms[kind](j/n) for j in range(1, n)]+[levels[-1]]
    mapped = redistribute_depth(nodes_m=nodes, tetrahedra=cells, depths_m=depths)
    solid.update(nodes_m=mapped, tetrahedra=cells, material_ids=[0]*len(cells), fixed=fixed)
    return dict(data, bath_nodes=bath)


def forecast():
    for n in (8, 16, 32):
        for kind in ("uniform", "front", "rear"):
            data = layered(n, kind)
            result = guided_modulation(**data, frequencies_Hz=[r*F0 for r in (.9, .97, 1, 1.03, 1.1)],
                                       capacity="consistent", first_mode=True,
                                       inertia=dict(density_kg_m3=[RHO], mass_per_s=DAMPING,
                                                    stiffness_s=0))
            rows = []
            for row in result["rows"]:
                mode = row["first_mode"]
                rows.append(dict(hz=row["frequency_Hz"], total=integrate(row, data["opd_weights"]),
                                 numerator=integrate(mode, data["opd_weights"])[0]*
                                 complex(*mode["denominator_per_s2"])))
            yield dict(n=n, kind=kind, kernel=result["first_thermal_numerator_m_per_K_s2"], rows=rows)


if __name__ == "__main__":
    print(json.dumps(list(forecast()), default=lambda x: [x.real, x.imag], allow_nan=False))
