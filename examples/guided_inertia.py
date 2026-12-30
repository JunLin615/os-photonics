"""Independent one-dimensional inertial and modal reflected-path controls."""
from cmath import sqrt, sin, cos, sinh, cosh
from math import pi
from scipy.integrate import quad
from os_physics import solve
from os_photonics.guided_adjoint import guided_modulation
from guided_modulation import model, evaluate, analytic, E, L, CV, K, ALPHA, HEAT, FORCE


RHO = 1000.
F0 = sqrt(E/RHO).real/(4*L)
FREQUENCIES = (1000, 10000, .9*F0, F0, 1.1*F0)
DAMPING = .04*2*pi*F0


def continuum(hz):
    omega = 2*pi*hz
    q = sqrt((omega**2-1j*omega*DAMPING)*RHO/E)
    k = sqrt(1j*omega*CV/K)
    force = 2*FORCE/L**2*sin(q*L)/(E*q*cos(q*L))
    # s is distance to the rear divided by L. The virtual strain
    # is -cos(q L s)/(E cos(q L)) under unit front pressure.
    def integrand(s):
        return sinh(k*L*s)/cosh(k*L)*cos(q*L*s)/cos(q*L)
    real = quad(lambda s: integrand(s).real, 0, 1, epsabs=1e-13, epsrel=1e-12)[0]
    imag = quad(lambda s: integrand(s).imag, 0, 1, epsabs=1e-13, epsrel=1e-12)[0]
    heat = -2*ALPHA*HEAT*complex(real, imag)/(L*K*k)
    return heat, force


def modes(inputs):
    structure = inputs["structure"]
    materials = [dict(v, rho_kg_m3=RHO) for v in structure["materials"]]
    free = 3*len(structure["nodes_m"])-len(structure["fixed"])
    result = solve(dict(structure, kind="solid_modes", materials=materials, modes=free))
    print("First mode Hz", F0, result["frequency_Hz"][0])
    weights = list(zip(inputs["observe"], inputs["opd_weights"]))
    factors = [(2*pi*f, sum(w*shape[i][2] for i, w in weights))
               for f, shape in zip(result["frequency_Hz"], result["mode_shapes"])]
    for hz in FREQUENCIES:
        omega = 2*pi*hz
        yield sum(2*FORCE*x*x/(v*v-omega*omega+1j*omega*DAMPING) for v, x in factors)


def errors(values, reference):
    return [abs(v/r-1) for v, r in zip((*values, sum(values)), (*reference, sum(reference)))]


def one_dof():
    # Unit tetrahedron. Only the front origin moves and heats.
    material = dict(E_Pa=12, nu=0, alpha_per_K=1e-6)
    solid = dict(frame="bench", nodes_m=[[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]],
                 tetrahedra=[[0, 1, 2, 3]], material_ids=[0], materials=[material],
                 fixed=[i for i in range(12) if i != 2])
    request = dict(source="one DOF control", structure=solid, triangles=[[0, 1, 2]],
                   opd_weights=[1, 0, 0], observe=[0, 1, 2], bath_nodes=[1, 2, 3],
                   conductivity_W_mK=[2], capacity_J_m3K=[60], frequencies_Hz=[0, .25, 1],
                   inertia=dict(density_kg_m3=[60], mass_per_s=.2, stiffness_s=.03))
    for mode, capacity in (("consistent", 1.), ("lumped", 2.5)):
        for row in guided_modulation(**request, capacity=mode)["rows"]:
            w = 2*pi*row["frequency_Hz"]
            f = 2/(4-w*w+1j*w*(.2+.03*4))
            h = -f*12e-6/24/(1+1j*w*capacity)
            for name, part in (("real", complex(f).real), ("imag", complex(f).imag)):
                assert abs(row[name]["force_per_N"][0][2]-part) < 1e-12
                assert abs(row[name]["heat_per_W"][0]-getattr(h, name)) < 1e-18
    try:
        bad = dict(request, inertia=dict(request["inertia"], mass_per_s=-1))
        guided_modulation(**bad, capacity="consistent")
    except ValueError:
        pass
    else:
        raise AssertionError("negative damping accepted")


def study():
    refs = [continuum(hz) for hz in FREQUENCIES]
    for hz, r in zip(FREQUENCIES, refs):
        print("quasistatic", hz, r, errors(analytic(hz), r))
    for n in (2, 4, 8):
        data = dict(model(n), inertia=dict(density_kg_m3=[RHO], mass_per_s=DAMPING, stiffness_s=0))
        rows = list(evaluate(data, "consistent", FREQUENCIES))
        if n == 2:
            diff = [abs(row[1]-v) for row, v in zip(rows, modes(data))]
            print("modal difference", diff)
            assert max(diff) <= 1e-18
        residuals = [errors(v, r) for v, r in zip(rows, refs)]
        passes = [sum(v <= .05 for v in axis) for axis in zip(*residuals)]
        assert passes == [{2: 2, 4: 3, 8: 4}[n]]*3
        assert all(v > .05 for v in residuals[3])
        print(n, residuals, passes)


if __name__ == "__main__":
    one_dof()
    study()
