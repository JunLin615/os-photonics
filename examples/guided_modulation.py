"""Continuum, frequency-domain and transient pump ripple comparisons."""
from cmath import cosh, exp, sqrt
from math import cos, pi
from os_photonics.guided_adjoint import guided_modulation
from os_photonics.patch_loads import patch_loads
from os_physics import solve
from patch_observable import guided_model, rectangle


L = 1e-4
CV = 1e6
K = 100.
ALPHA = 1.5e-8
E = 1e6
HEAT = .125
FORCE = .375/299792458


def analytic(f):
    k = sqrt(2j*pi*f*CV/K)
    depth = (1-1/cosh(k*L))/k**2 if f else L**2/2
    return -2*ALPHA*HEAT*depth/(K*L**2), 2*FORCE/(E*L)


def model(n):
    data, _, _, _ = guided_model(None, n)
    inputs = {k: data[k] for k in ("structure", "triangles", "observe", "bath_nodes", "conductivity_W_mK")}
    weights = dict.fromkeys(data["observe"], 0.)
    for face in data["triangles"]:
        for i in face:
            weights[i] += 1/(3*len(data["triangles"]))
    return dict(inputs, source="synthetic guided area mean", opd_weights=list(weights.values()),
                capacity_J_m3K=[CV])


def evaluate(inputs, rule, frequencies, steps=None):
    result = guided_modulation(**inputs, capacity=rule, frequencies_Hz=frequencies, steps_per_cycle=steps)
    for row in result["rows"]:
        def integral(part):
            signal = row[part]
            weights = inputs["opd_weights"]
            h = HEAT*sum(w*x for w, x in zip(weights, signal["heat_per_W"]))
            f = FORCE*sum(w*x[2] for w, x in zip(weights, signal["force_per_N"]))
            return h, f
        yield tuple(complex(x, y) for x, y in zip(integral("real"), integral("imag")))


def grid():
    target = (0, 100, 1000, 10000)
    for n in (2, 4, 8):
        inputs = model(n)
        for rule in ("lumped", "consistent"):
            for hz, (h, f) in zip(target, evaluate(inputs, rule, target)):
                a, b = analytic(hz)
                assert abs(f-b) < 1e-21
                errors = abs(h/a-1), abs((h+f)/(a+b)-1)
                failed_heat = (n == 2 and rule == "lumped" and hz == 10000)
                assert (errors[0] > .05) == failed_heat and errors[1] <= .05
                print("grid", n, rule, hz, h, errors, flush=True)


def transient(m, cycles=2):
    inputs = model(2)
    structure, triangles = inputs["structure"], inputs["triangles"]
    nodes = structure["nodes_m"]
    receiver = dict(frame="bench", nodes_m=nodes, triangles=triangles)
    mapped = patch_loads(source="synthetic uniform DC illumination", footprint=rectangle(0, L, L),
                         receiver=receiver, flux_W_m2=[2*HEAT/L**2]*4,
                         traction_Pa=[[0, 0, 2*FORCE/L**2]]*4, origin_m=[0]*3, normal_z=-1)
    assert mapped["status"] == "full"
    load = mapped["covered_loads"]
    heat = dict(load["heat"], target_normals=load["target_normals"], max_angle_deg=.1)
    hz = 1000
    samples = list(range((cycles-1)*m+1, cycles*m+1))
    report = solve(dict(kind="assembly", structure=structure, absorption=heat,
                        triangles=triangles, observe=inputs["observe"], conductivity_W_mK=[K],
                        fixed_K={str(i): 300 for i in inputs["bath_nodes"]}, reference_K=300,
                        times_s=[j/(m*hz) for j in range(cycles*m+1)], initial_K=[300]*len(nodes),
                        capacity_J_m3K=[CV], tolerance_m=1e-12, snapshot_indices=samples,
                        power_scale=[1+.5*cos(2*pi*j/m) for j in range(1, cycles*m+1)]))
    assert not report["projection"]["uncovered_indices"] and not report["projection"]["multiple_indices"]
    assert abs(report["projection"]["mapped_W"]-2*HEAT) < 1e-13
    force = solve(dict(kind="transfer", operation="force", mesh_frame="bench", nodes_m=nodes,
                       triangles=triangles, tolerance_m=1e-12, target_normals=load["target_normals"],
                       max_angle_deg=.1, **load["force"]))
    assert force["triangle_indices"] == report["projection"]["triangle_indices"]
    static = solve(dict(structure, kind="solid", loads_N=force["loads_N"]))

    def mean(snapshot):
        u = snapshot["structure"]["displacement_m"]
        return 2*sum(w*u[i][2] for w, i in zip(inputs["opd_weights"], inputs["observe"]))
    amplitude = 2/m*sum(mean(s)*exp(-2j*pi*j/m) for s, j in zip(report["snapshots"], samples))
    static_force = mean(dict(structure=static))/2
    # Test the area-mean thermal identity from the temperature field.
    # Each tetrahedron on this regular mesh has the same volume.
    cells = structure["tetrahedra"]
    def thermal_path(j):
        rise = [t-300 for t in report["history_K"][j]]
        return -2*ALPHA*L*sum(rise[i] for cell in cells for i in cell)/(4*len(cells))
    from_temperature = 2/m*sum(thermal_path(j)*exp(-2j*pi*j/m) for j in samples)
    assert abs(amplitude-from_temperature) < 1e-21
    discrete, predicted_force = next(evaluate(inputs, "lumped", [hz], m))
    assert abs(static_force-predicted_force) < 1e-21
    continuous, _ = next(evaluate(inputs, "lumped", [hz]))
    print("transient", cycles, m, amplitude, abs(discrete-amplitude), abs(continuous-amplitude))
    return abs(discrete-amplitude)


if __name__ == "__main__":
    grid()
    # Preserve the original two-period misses. A third period is a
    # separate startup diagnostic, not part of the registered test.
    assert transient(16) > 1e-18
    assert transient(64) <= 1e-18
    assert transient(16, 3) < 1e-21
    assert transient(64, 3) < 1e-21
