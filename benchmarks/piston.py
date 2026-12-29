"""Synthetic signed exposure controls, then two fixed OS Physics area sensors."""
import json
import math
import sys
from pathlib import Path
import numpy as np
from scipy.special import j0
from os_photonics import solve
from os_physics.project import run

W = 633.
K = 4*math.pi/W
q = solve({"task":"examples"})["piston"]
records = []


def replay(case):
    result = solve(case)["result"]
    assert result["status"] == "integrated"
    lo, hi = case["window_s"]
    assert abs(sum(result["expected_e"])-(hi-lo)*case["rate_e_s"]) < 1e-7
    return result


tri = replay(q)
assert abs(tri["rms_nm"]-W/math.sqrt(48)) < 1e-10
assert abs(complex(*tri["coherence"])) < 1e-12
records.append(dict(wave="triangle", **tri))
A = math.pi*math.sqrt(2/3)
for n in (64, 256, 1024, 4096):
    history = [[i/n, A*math.sin(2*math.pi*i/n)/K] for i in range(n+1)]
    s = replay(dict(q, source="sampled sine", history_s_nm=history))
    err = abs(complex(*s["coherence"])-j0(A))
    assert err < 5/n**2
    records.append(dict(wave="sine", gap=err, **s))
assert abs(s["rms_nm"]-tri["rms_nm"]) < 2e-5
assert abs(s["fractions"][0]-.459897) < 1e-6
partial = replay(dict(q, window_s=[.25,.625], theta_rad=math.pi/2))
assert abs(partial["fractions"][0]-(.5-1/math.pi)) < 1e-12
records.append(dict(wave="triangle shifted", **partial))

# Physics 45e0f5c. x in [0,20] mm, y in [0,10] mm. z independent of y.
# For this synthetic mapping positive displacement increases the optical path.
path = Path(sys.argv[1])/"studies"/"area_history.json"
data = json.loads(path.read_text(encoding="utf8"))
sensors = run(data, "area_history")["sensors"]
assert data["x_edges_m"] == [0,.02] and data["y_edges_m"] == [0,.01]
assert data["times_s"] == [0,.001,.003]
field = np.array(data["displacement_m"])*1e9
np.testing.assert_allclose(field, [[[0,0]]*2, [[0,6]]*2, [[0,-6]]*2])
assert data["sensors"][1]["corners"] == [0,1,0,1]


def area(j, n):
    sensor = data["sensors"][j]
    assert sensor["bounds_m"] == [0,.02,0,.01]
    nodes, weights = np.polynomial.legendre.leggauss(n)
    x = (nodes+1)/2
    weights = weights/2 if j == 0 else weights*x
    cases = []
    for u in x:
        z = field[:,0,0]*(1-u)+field[:,0,1]*u
        cases.append(dict(q, history_s_nm=list(map(list, zip(data["times_s"], z.tolist()))),
                          window_s=sensor["window_s"], theta_rad=math.pi/2,
                          frame=data["frame"], clock="area_history s",
                          source="os-physics 45e0f5c signed Q1"))
    results = [r["result"] for r in solve(cases)]
    mean = weights @ [r["mean_nm"] for r in results]
    assert abs(mean-sensors[j]["mean_m"]*1e9) < 1e-11
    counts = weights @ [r["expected_e"] for r in results]
    c = weights @ [complex(*r["coherence"]) for r in results]
    zones = [dict(id=str(i),weight=float(weights[i]),z_nm=[v for _,v in case["history_s_nm"]])
             for i,case in enumerate(cases)]
    matched = solve(dict(task="modeexposure",times_s=data["times_s"],zones=zones,
                         window_s=sensor["window_s"],theta_rad=math.pi/2,rate_e_s=q["rate_e_s"],
                         source="os-physics 45e0f5c signed Q1",clock="area_history s",
                         wavelength_nm=W,frame=data["frame"],positive="away",interpolation="linear"))["result"]
    assert matched["status"] == "integrated"
    np.testing.assert_allclose(matched["area_expected_e"],counts,atol=1e-9,rtol=0)
    assert abs(complex(*matched["mean_amplitude"])-c)<1e-12
    return mean, counts, c, matched


for j in range(2):
    mean, counts, c, matched = area(j, 12)
    _, _, coarse, few = area(j, 4)
    assert abs(matched["coupled"]-few["coupled"])<1e-12
    assert abs(c-coarse) < 1e-12
    # Independent series for z=u*v. u uniform or density 2u. In the
    # second shutter v runs 3→6 and 6→0 in duration ratio 1:2.
    def moment(k):
        if j == 0:
            return (6**k if k%2 == 0 else 0)/(k+1)**2
        return 2/(k+2)*((6**(k+1)-3**(k+1))/3+2*6**k)/(3*(k+1))
    exact = sum((1j*K)**k*moment(k)/math.factorial(k) for k in range(15))
    assert abs(c-exact) < 1e-12
    assert abs(counts[0]/sum(counts)-(1-c.imag)/2) < 1e-12
    assert abs(c-np.exp(1j*K*mean)) > 1e-4
    # Independent spatial double moment. X and Y are independent draws
    # from the same matched intensity, V is the shared time trajectory.
    def pupil(k):
        return (j+1)/(k+j+1)
    def difference(k):
        return sum((-1)**r * math.comb(k,r)*pupil(r)*pupil(k-r) for r in range(k+1))
    expected = sum((-1)**(k//2)*K**k*moment(k)*difference(k)/(pupil(k)*math.factorial(k))
                   for k in range(0,15,2))
    assert abs(matched["coupled"]-expected)<1e-12
    assert abs(matched["temporal_variance"]-(expected-abs(exact)**2))<1e-12
    rejected = sum(counts)*(1-expected)/2
    assert abs(matched["rejected_e"]-rejected)<1e-8
    np.testing.assert_allclose(matched["expected_e"],counts-rejected/2,rtol=0,atol=1e-8)
    records.append(dict(sensor=j, coupled=expected, rejected_e=rejected,
                        fixed_port_e=matched["expected_e"], window_s=data["sensors"][j]["window_s"],
                        mean_nm=float(mean), coherence=[float(c.real),float(c.imag)],
                        expected_e=counts.tolist(), gap=float(abs(c-exact))))

    # Row-major Physics corners -> CCW lower-left-first receiver.
    order = [0,1,3,2]
    sensor = data["sensors"][j]
    weights = sensor.get("corners",[1]*4)
    rectangle = dict(vertices=[[0,0],[1,0],[1,1],[0,1]],cells=[[0,1,2,3]],
                     intensity=[weights[i] for i in order])
    rows = (2*field.reshape(-1,4)[:,order]).tolist()
    request = dict(task="phaseface",receiver_uv=rectangle,orders=[[0,0]],wavelength_nm=W,
                   opd_nm=rows,source="os-physics 45e0f5c signed Q1",
                   exposure=dict(times_s=data["times_s"],clock="area_history s",
                                 window_s=sensor["window_s"],theta_rad=math.pi/2,
                                 rate_e_s=q["rate_e_s"],interpolation="linear"))
    direct = solve(request)["result"]["modes"][0]
    assert abs(complex(*direct["mean_amplitude"])-exact)<1e-12
    assert abs(direct["mean_power"]-expected)<1e-12
    np.testing.assert_allclose(direct["expected_e"],matched["expected_e"],atol=1e-8,rtol=0)
    records.append(dict(rectangular_sensor=j,intensity=rectangle["intensity"],**direct))
    if j == 0:
        uniform = matched


def triangular(n, reverse, extra_twist):
    # u=x/20 mm, v=y/10 mm. Keep the actual signed affine control.
    # The second control deliberately multiplies it by v in Photonics.
    points = [[i/n,j/n] for j in range(n+1) for i in range(n+1)]
    faces = []
    for j in range(n):
        for i in range(n):
            a = j*(n+1)+i
            b,c,d = a+1,a+n+2,a+n+1
            faces.extend([[a,b,d],[b,c,d]] if reverse else [[a,b,c],[a,c,d]])
    rows = []
    for z in field:
        def path_nm(u,v):
            value = (1-v)*((1-u)*z[0,0]+u*z[0,1])+v*((1-u)*z[1,0]+u*z[1,1])
            return float(2*value*(v if extra_twist else 1))
        rows.append([path_nm(*p) for p in points])
    shutter = [0,.001] if extra_twist else data["sensors"][0]["window_s"]
    return dict(task="phaseface",wavelength_nm=W,receiver_uv=dict(vertices=points,triangles=faces),
                orders=[[0,0]],opd_nm=rows,
                source="synthetic uv twist" if extra_twist else "os-physics 45e0f5c signed Q1",
                exposure=dict(times_s=data["times_s"],clock="area_history s",window_s=shutter,
                              theta_rad=math.pi/2,rate_e_s=q["rate_e_s"],interpolation="linear"))


# Synthetic additional control z = 6 nm * u * v * (t/1 ms).
# Moment E[(u v t')^k] = (k+1)^(-3). For power use two pupil
# samples with a shared t', giving E[((uv-u'v')t')^k].
def delta(k):
    return sum((-1)**i*math.comb(k,i)/((1+i)*(1+k-i))**2 for i in range(k+1))


reference = sum((6j*K)**k/((1+k)**3*math.factorial(k)) for k in range(15))
power = sum((-1)**(k//2)*(6*K)**k*delta(k)/math.factorial(k+1) for k in range(0,15,2))
for reverse in (False,True):
    cases = [triangular(1,reverse,False)]+[triangular(n,reverse,True) for n in (1,2,4,8)]
    modes = [r["result"]["modes"][0] for r in solve(cases)]
    np.testing.assert_allclose(modes[0]["expected_e"],uniform["expected_e"],rtol=0,atol=1e-8)
    assert abs(modes[0]["mean_power"]-uniform["coupled"])<1e-12
    records.append(dict(affine=True,reverse=reverse,**modes[0]))
    for n,m in zip((1,2,4,8),modes[1:]):
        bias = m["mean_amplitude"][1]-reference.imag
        gap = m["mean_power"]-power
        assert .00495 < bias*n*n*(-1 if reverse else 1) < .00498
        assert abs(gap)<.000034/n**4
        records.append(dict(synthetic_twist=True,n=n,reverse=reverse,
                            imag_bias=bias,power_bias=gap,**m))

# Compare the same synthetic uv test without splitting the rectangle.
case = triangular(1,False,True)
case["receiver_uv"] = dict(vertices=case["receiver_uv"]["vertices"],cells=[[0,1,3,2]])
direct = solve(case)["result"]["modes"][0]
assert abs(complex(*direct["mean_amplitude"])-reference)<1e-12
assert abs(direct["mean_power"]-power)<1e-12
records.append(dict(rectangular_twist=True,**direct))
print(json.dumps(records))
