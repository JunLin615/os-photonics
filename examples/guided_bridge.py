"""Compare transferred patch loads and interpolated continuum front paths."""
import numpy as np
from os_physics import solve
from os_photonics.patch_loads import patch_loads
from os_photonics.guided_adjoint import guided_modulation
from guided_patch import response, A, B, PUMP, F0, L, HEAT, FORCE
from guided_transverse import build

DRIVES = [F0*r for r in (0., .985, 1.015, 1.71, 2.24, 3.07)]


def mapped(data, rect, pump=False):
    (x, u), (y, v) = [[s*L for s in r] for r in rect]
    footprint = dict(frame="bench", nodes_m=[[x,y,0], [u,y,0], [u,v,0], [x,v,0]],
                     triangles=[[0, 1, 2], [0, 2, 3]])
    area = (u-x)*(v-y)
    nodes = data["structure"]["nodes_m"]
    receiver = dict(frame="bench", nodes_m=nodes, triangles=data["triangles"])
    p, f = (HEAT, FORCE) if pump else (1., 0.)
    result = patch_loads(source="rectangular patch", footprint=footprint, receiver=receiver,
                         normal_z=-1, origin_m=[0]*3, flux_W_m2=[p/area]*4,
                         traction_Pa=[[0, 0, f/area]]*4)
    assert result["status"] == "full"
    front = data["observe"]
    ref = result["nodal_reference"]
    if not pump:
        return np.asarray(ref["nodal_power_W"])[front]
    loads = result["covered_loads"]
    base = dict(kind="transfer", mesh_frame="bench", nodes_m=nodes, triangles=data["triangles"],
                target_normals=loads["target_normals"], max_angle_deg=.1, tolerance_m=1e-12)
    heat = solve(dict(base, operation="power", **loads["heat"]))
    force = solve(dict(base, operation="force", **loads["force"]))
    for row in (heat, force):
        assert not row["multiple_indices"] and not row["uncovered_indices"]
        assert row["triangle_indices"] == result["receiver_faces"]
    powers = np.asarray(heat["nodal_power_W"])
    forces = np.asarray(force["loads_N"])
    errors = abs(powers-ref["nodal_power_W"]).sum()/p, abs(forces-ref["loads_N"]).sum()/f
    print("normalized transfer errors", errors)
    assert max(errors) <= 1e-10
    return powers[front], forces[front]


def combine(row, powers, forces):
    def part(field):
        return [powers @ field["heat_per_W"], (forces*field["force_per_N"]).sum()]
    terms = np.array(part(row["real"]))+1j*np.array(part(row["imag"]))
    return np.append(terms, terms.sum())


def study(n):
    data = build(n)[0]
    weights = mapped(data, B)-mapped(data, A)
    assert abs(sum(weights)) < 1e-12
    powers, forces = mapped(data, PUMP, True)
    xy = np.asarray(data["structure"]["nodes_m"])[data["observe"], :2].tolist()
    data["opd_weights"] = weights.tolist()
    data["source"] = "rectangular B minus A"
    result = guided_modulation(**data, frequencies_Hz=DRIVES)
    for row in result["rows"]:
        hz = row["frequency_Hz"]
        def reference(order):
            avg = response(hz, order, B)-response(hz, order, A)
            nodes = response(hz, order, None, sample_xy_m=xy)
            return np.array([avg, nodes @ weights])
        ref, interpolated = reference(256)
        changes = reference(384)-[ref, interpolated]
        resolved = (abs(changes) <= .001*abs(ref)+1e-23).all(axis=0)
        raw = combine(row, powers, forces)
        errors = np.array([raw-ref, interpolated-ref, raw-interpolated])
        print(n, hz, "changes m", changes, "resolved", resolved, "errors m", errors)
        yield resolved & (abs(errors) <= .05*abs(ref)+1e-22)


if __name__ == "__main__":
    for n in (4, 8, 12):
        passed = np.array(list(study(n)))
        print("counts", n, passed.sum(axis=0).tolist(), passed.all(axis=(1, 2)).sum())
