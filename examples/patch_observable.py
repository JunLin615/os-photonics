"""Independent readout mesh and a synthetic differential reflected probe."""
from math import isclose
from os_physics import solve
from os_photonics import session
from os_photonics.film_probe import patch_probe
from os_photonics.patch_observable import patch_observable


def rectangle(x0, x1, length=1.):
    return dict(frame="bench", nodes_m=[[x0, 0, 0], [x1, 0, 0], [x1, length, 0], [x0, length, 0]],
                triangles=[[0, 1, 2], [0, 2, 3]])


def control():
    # q=2x, f=(0,0,2y-1), s_q=x, s_z=y. A half-width mask
    # retains integral 1/12 + 1/12, omits 7/12 + 1/12.
    square = rectangle(0, 1)
    sensor = dict(square, source="analytic weights", unit="K", triangles=[[0, 3, 1], [1, 3, 2]],
                  heat_per_W=[0, 1, 1, 0], force_per_N=[[0, 0, y] for y in (0, 0, 1, 1)],
                  absolute_error=dict(heat_per_W=[.1]*4, force_per_N=[[0]*3]*4))
    case = dict(source="analytic loads", footprint=square, retained=rectangle(0, .5),
                flux_W_m2=[0, 2, 2, 0], traction_Pa=[[0, 0, f] for f in (-1, -1, 1, 1)])
    report = patch_observable(**case, sensitivity=sensor)
    assert isclose(report["retained"]["value"], 1/6)
    miss = report["omitted"]
    assert isclose(miss["value"], 2/3)
    assert isclose(miss["coefficient_radius"], .075)
    for sign in (-1, 1):
        shifted = dict(sensor, heat_per_W=[v+sign*.1 for v in sensor["heat_per_W"]])
        value = patch_observable(**case, sensitivity=shifted)["omitted"]["value"]
        assert isclose(value, miss["interval"][int(sign > 0)])
    unknown = patch_observable(**case, sensitivity=dict(sensor, **rectangle(0, .5)))
    assert unknown["retained"]["status"] == "computed"
    assert unknown["omitted"]["status"] == "unresolved"
    assert unknown["omitted"]["missing_sensitivity_m2"] == .5
    assert unknown["omitted"]["power_W"] == .75
    assert unknown["omitted"]["value"] is None
    print("Analytic omission", miss)


def guided_model(run, n=2):
    length = 1e-4
    area = length**2
    mesh = solve(dict(kind="mesh", frame="bench", size_m=[length]*3, shape=[n]*3, mirror_axes="xy"))
    nodes, cells = mesh["nodes_m"], mesh["tetrahedra"]
    top, bath = mesh["node_sets"]["z-"], mesh["node_sets"]["z+"]
    triangles = mesh["faces"]["z-"]
    fixed = [3*i+j for i in range(len(nodes)) for j in (0, 1)]+[3*i+2 for i in bath]
    structure = dict(frame="bench", nodes_m=nodes, tetrahedra=cells, material_ids=[0]*len(cells),
                     materials=[dict(E_Pa=1e6, nu=0, alpha_per_K=1.5e-8)], fixed=fixed)
    def edge(x):
        return next(i for i in top if isclose(nodes[i][0], x) and isclose(nodes[i][1], length/2))
    left, right = edge(0), edge(length)
    model = dict(structure=structure, triangles=triangles, conductivity_W_mK=[100],
                 bath_nodes=bath, reference_K=300, observe=top, area_m2=[area/len(top)]*len(top),
                 wavelength_nm=633, tolerance_m=1e-12, max_angle_deg=.1, run=run)
    return model, length, left, right


def guided_sensor(model, left, right):
    structure, triangles = model["structure"], model["triangles"]
    nodes, top, bath = structure["nodes_m"], model["observe"], model["bath_nodes"]
    def read(solid):
        u = solid["displacement_m"]
        return 2*(u[right][2]-u[left][2])
    # Columns of the solid and assembly transfer operators. With lateral
    # guides transverse loads have identically zero displacement response.
    heat, forces = [], []
    for i in top:
        point = dict(frame="bench", source="synthetic nodal heat", points_m=[nodes[i]],
                     power_W=[.1], total_W=.1)
        thermal = solve(dict(kind="assembly", structure=structure, triangles=triangles,
                             conductivity_W_mK=[100], absorption=point, observe=top,
                             fixed_K={str(k): 300 for k in bath}, reference_K=300))
        loads = [[0., 0., 0.] for _ in nodes]
        loads[i][2] = 1e-9
        mechanical = solve(dict(structure, kind="solid", loads_N=loads))
        heat.append(read(thermal["structure"])/.1)
        forces.append([0, 0, read(mechanical)/1e-9])
    index = {v: i for i, v in enumerate(top)}
    sensor = dict(frame="bench", source="synthetic signed nodal OPD response", unit="m",
                  nodes_m=[nodes[i] for i in top], triangles=[[index[i] for i in t] for t in triangles],
                  heat_per_W=heat, force_per_N=forces)
    return sensor


def differential(run):
    model, length, left, right = guided_model(run)
    sensor = guided_sensor(model, left, right)
    area = length**2
    index = {v: i for i, v in enumerate(model["observe"])}
    # Same opaque-limit 0.5 W pump as the guided example.
    inputs = dict(source="synthetic uniform 532 nm pump", flux_W_m2=[.25/area]*4,
                  traction_Pa=[[0, 0, .75/(299792458*area)]]*4)
    full = rectangle(0, length, length)
    def forward(footprint):
        out = patch_probe(**inputs, footprint=footprint, normal_z=-1, origin_m=[0, 0, 0], **model)
        assert out["status"] == "computed"
        def difference(wave):
            d = wave["opd_m"]
            return d[index[right]]-d[index[left]]
        return {k: difference(w) for k, w in out["probe"]["wavefront"].items()}
    uncut = forward(full)
    responses = []
    for shift in (0, 3*length/8):
        keep = rectangle(shift, shift+5*length/8, length)
        report = patch_observable(**inputs, footprint=full, retained=keep, sensitivity=sensor)
        direct = forward(keep)
        miss = report["omitted"]
        assert abs(miss["value"]-(uncut["joint"]-direct["joint"])) < 1e-21
        assert abs(miss["heat"]-(uncut["heat"]-direct["heat"])) < 1e-21
        assert abs(miss["force_xyz"][2]-(uncut["force"]-direct["force"])) < 1e-21
        assert abs(miss["value"]) <= miss["absolute_contribution_bound"]
        responses.append(miss["value"])
        assert isclose(miss["power_W"], .09375, rel_tol=1e-12)
        print("Omitted W", miss["power_W"], "OPD m", miss,
              "direct m", uncut["joint"]-direct["joint"])
    assert responses[0]*responses[1] < 0 and abs(sum(responses)) < 1e-21


if __name__ == "__main__":
    control()
    with session() as run:
        differential(run)
