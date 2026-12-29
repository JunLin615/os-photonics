"""Signed polarization contrast from local absorption through heat diffusion."""
import json
from math import cosh, fsum, isclose, pi, sin
from os_photonics import solve
from os_physics import solve as physics

case = {"task":"subvoxel","wavelength_nm":532,"substrate_n":1.5,"pitch_nm":20,"origin_nm":[-20,0,30],"cells":[{"ijk":[1,0,0],"n":[1.8,0.08]},{"ijk":[2,1,1],"n":[2,0.1]},{"ijk":[0,1,1],"n":[2,0.1]}],"polarization":[[1,0],[-1,0]],"basis":True,"heat":{"source":"synthetic","irradiance_W_m2":100000000}}
plus, minus = [r["result"]["heat"] for r in solve([
    dict(case, polarization=[[1, 0], [v, 0]]) for v in (1, -1)])]
assert plus["status"] == minus["status"] == "computed"
assert isclose(plus["power_W"], minus["power_W"], rel_tol=1e-10)

# Interface plane at z=0. Above it model a uniform conductor, bonded to
# an ideal fixed-temperature reservoir at z=0 and insulated elsewhere.
d, bath, conductivity = 20e-9, 300., 1.
origin = [-1.5*d, -.5*d, 0.]
height, area, a = 3*d, 6*d*d, pi/(3*d)


def transfer(heat, m):
    nx, ny, nz = 3*m, 2*m, 3*m
    step = d/m
    density = [0.]*(nx*ny*nz)
    for cell in heat["cells"]:
        ijk = [round((x-o)/d-.5) for x, o in zip(cell["center_m"], origin)]
        assert all(abs(o+(j+.5)*d-x) < 1e-18
                   for j, x, o in zip(ijk, cell["center_m"], origin))
        assert isclose(cell["volume_m3"], d**3, rel_tol=1e-12)
        i, j, k = ijk
        assert 0 <= i < 3 and 0 <= j < 2 and 0 <= k < 3
        for z in range(k*m, (k+1)*m):
            for y in range(j*m, (j+1)*m):
                for x in range(i*m, (i+1)*m):
                    density[x+nx*(y+ny*z)] += cell["density_W_m3"]
    assert isclose(fsum(density)*step**3, heat["power_W"], rel_tol=1e-12)
    grid = dict(frame="bench", shape=[nx, ny, nz], spacing_m=[step]*3, origin_m=origin,
                k_W_mK=conductivity, generation_W_m3=density, faces={"z-": dict(temperature_K=bath)})
    result = physics(dict(kind="thermal", grid=grid))
    assert isclose(fsum(result["environment_W"]), heat["power_W"], rel_tol=2e-7)
    top = [t-bath for t in result["temperature_K"][-nx*ny:]]
    # Integrate -cos(pi*x/L) exactly on each constant-temperature pixel.
    weights = [(sin(a*i*step)-sin(a*(i+1)*step))/(a*step) for i in range(nx)]
    moment = fsum(t*weights[j % nx] for j, t in enumerate(top))/(nx*ny)
    mean = fsum(top)/(nx*ny)
    expected = fsum(c["power_W"]*c["center_m"][2] for c in heat["cells"])/(area*conductivity)
    assert abs(mean-expected) < 1e-8
    return moment, mean


def analytic(heat):
    # Integrate the Green function of the first insulated lateral mode.
    diff = fsum((c["ijk"][0]-1)*c["power_W"] for c in heat["cells"])
    zfactor = (cosh(a*height)-cosh(a*(height-d)))/(d*a*a*cosh(a*height))
    return diff*sin(a*d)/(a*d)*zfactor/(area*conductivity)


reference = analytic(plus)
assert 2.46e-4 < reference < 2.48e-4 and abs(reference+analytic(minus)) < 1e-14
previous = 1.
for m in (1, 2, 4):
    value, mean = transfer(plus, m)
    reflected, other_mean = transfer(minus, m)
    error = abs(value/reference-1)
    assert abs(value+reflected) < 1e-9 and abs(mean-other_mean) < 1e-9
    assert error < previous*.3
    previous = error
    print(json.dumps(dict(refinement=m, absorbed_W=plus["power_W"], mean_K=mean,
                          odd_K=value, mirrored_K=reflected, analytic_K=reference, relative=error)))
assert previous < .003
