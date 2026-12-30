"""Synthetic Gaussian absorption on two P1 triangles. Units are explicit."""
from cmath import exp
from math import erf, pi, sqrt
from os_photonics import solve
from os_physics import solve as physics

# Free-standing lossy slab. Sum internal returns analytically.
n = 2+.1j
r = (1-n)/(1+n)
p = exp(2j*pi*n*150/600)
reflection = r*(1-p*p)/(1-r*r*p*p)
transmission = (1-r*r)*p/(1-r*r*p*p)
A = 1-abs(reflection)**2-abs(transmission)**2

def cumulative(u):
    """Marginal mass in [0,u] in normalized aperture coordinates."""
    return (erf(sqrt(2)*(2*u-1))+erf(sqrt(2)))/2

# Node 2 receives min(u,v) on the 02 diagonal. Integrate its survival
# function. Symmetry and partition of unity fix the other three nodes.
N = 8192
captured = cumulative(1)
total = A*captured**2
corner = A*sum((captured-cumulative((i+.5)/N))**2 for i in range(N))/N
off = total/2-corner
nodes = [[0,0,0],[.002,0,0],[.002,.002,0],[0,.002,0]]
source = "synthetic Gaussian, unit local thermalization, surface z=0"
for diagonal, triangles in [("02",[[0,2,1],[0,3,2]]), ("13",[[0,3,1],[1,3,2]])]:
    expected = [corner if str(i) in diagonal else off for i in range(4)]
    prior = 1
    for size in [1,4,8,16]:
        spot = dict(power_W=1, center_x_mm=[1,1], center_y_mm=[1,1],
                    radius_mm=[1,1], diagonal=diagonal)
        footprint = dict(source=source, x_mm=[0,2], y_mm=[0,2], shape=[size,size],
                         slope_nm_per_mm=[0], error_nm=[0], method="taylor", gaussian=spot)
        q = dict(task="tolerance", substrate_n=1, wavelength_nm=600, angle_deg=0,
                 polarization="s", layers=[dict(n=[2,.1], thickness_nm=150)],
                 scenarios=[dict(id="uniform", points=[dict(x_mm=0,y_mm=0)])],
                 footprint=footprint)
        out = solve(q)["result"]["scenarios"][0]["footprint"]["gaussian"]
        boxes = out["nodal_absorbed_W"]
        assert all(a <= v <= b for (a,b),v in zip(boxes,expected))
        assert out["absorbed_W"][0] <= total <= out["absorbed_W"][1]
        width = max(b-a for a,b in boxes)
        assert width < prior
        prior = width

        # Independent piecewise uniform approximation, conserving each
        # cell's exact watts while discarding its internal beam variation.
        step = .002/size
        mass = [cumulative((i+1)/size)-cumulative(i/size) for i in range(size)]
        grid = [(i,j) for j in range(size) for i in range(size)]
        result = physics(dict(kind="transfer", operation="footprints", frame="bench",
            mesh_frame="bench", source=source, nodes_m=nodes, triangles=triangles,
            points_m=[[(i+.5)*step,(j+.5)*step,0] for i,j in grid],
            power_W=[A*mass[i]*mass[j] for i,j in grid], total_W=total,
            cell_edges_m=[[step,0,0],[0,step,0]], tolerance_m=1e-12))
        assert not result["uncovered_indices"]
        loads = result["nodal_power_W"]
        assert abs(sum(loads)-total) < 1e-11
        bias = max(abs(a-b) for a,b in zip(loads,expected))
        print(diagonal,size,total,expected[2],boxes[2],loads[2],bias)
        if size == 1:
            assert bias > .01
    assert width < .00034 and bias < .0003

    # Prescribed OPD at a fixed interferometer reference plane per absorbed
    # watt, positive for a longer sample path. No further double pass.
    from math import exp as real_exp
    influence = dict(source="synthetic linear OPD model",
                     opd_m_per_W=[-1e-6,1e-6,1e-6,-1e-6])
    def evaluate(cx, coefficients=influence):
        beam = dict(spot, center_x_mm=cx, influence=coefficients)
        request = dict(q, footprint=dict(footprint, gaussian=beam, shape=[1,1]))
        return solve(request)["result"]["scenarios"][0]["footprint"]["gaussian"]

    nominal = evaluate([1.05,1.05])
    low,high = nominal["influence"]["opd_m"]
    # Truncated first moment in surface mm by integration by parts.
    def oracle(c):
        fraction = (erf(sqrt(2)*(2-c))+erf(sqrt(2)*c))/2
        boundary = (real_exp(-2*c*c)-real_exp(-2*(2-c)**2))/sqrt(8*pi)
        return A*captured*((c-1)*fraction+boundary)*1e-6

    assert 10e-9 < low <= oracle(1.05) <= high
    marginal = nominal["nodal_absorbed_W"]
    assert sum(min(a*k,b*k) for (a,b),k in zip(marginal,influence["opd_m_per_W"])) < 0
    low,high = evaluate([1.04,1.06])["influence"]["opd_m"]
    assert low <= oracle(1.04) < 10e-9 < oracle(1.06) <= high
    mirror = evaluate([.95,.95])["influence"]["opd_m"]
    assert mirror[0] <= -oracle(1.05) <= mirror[1]
    # A nonzero mixed term exercises the chosen triangulation.
    single = dict(influence, opd_m_per_W=[0,0,1e-6,0])
    a,b = evaluate([1,1],single)["influence"]["opd_m"]
    assert a <= expected[2]*1e-6 <= b
    print("Prescribed OPD", diagonal, oracle(1.05), low, high)
