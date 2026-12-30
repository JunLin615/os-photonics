"""Equal power and first depth moment, unequal time-resolved temperatures."""
import json
from math import cos, exp, expm1, fsum, isclose, pi
from os_photonics import solve
from os_physics import solve as thermal

# Synthetic full cubes in a uniform 20 x 20 x 180 nm conducting column.
d = 20e-9
area,height = d*d,9*d
k,capacity,bath = 1.,2e6,300.
power,stop = 1e-8,5e-9
times = [0.,1e-9,2e-9,stop,8e-9,15e-9,30e-9]
case = dict(task="subvoxel",wavelength_nm=532,substrate_n=1.5,pitch_nm=20,origin_nm=[0,0,30],
            cells=[dict(ijk=[0,0,j],n=[1.7,.03]) for j in (0,3,6)])
pupils = [dict(source="synthetic equal-depth experiment",power_W=.001,inner_na=a,na=b)
          for a,b in [(0,.55),(1.02,1.15),(1.37,1.49)]]
runs = [r["result"] for r in solve([dict(case,glass_pupil=p) for p in pupils])]
assert all(r["heat"]["status"]==r["beam"]["status"]=="computed" for r in runs)
depth = [r["heat"]["centroid_m"][2] for r in runs]
assert depth[0]>depth[1]>depth[2]
f = (depth[1]-depth[2])/(depth[0]-depth[2])


def configure(shares):
    groups = [dict(p,power_W=p["power_W"]*power*w/r["heat"]["power_W"])
              for p,w,r in zip(pupils,shares,runs) if w]
    # Solve again at the selected incident powers. Mutually incoherent.
    sources = [q["result"]["heat"] for q in solve([dict(case,glass_pupil=p) for p in groups])]
    cells = [0.]*9
    for heat in sources:
        assert heat["status"]=="computed"
        for c in heat["cells"]:
            x,y,z = c["center_m"]
            j = round(z/d-.5)
            assert x==y==0 and 0<=j<9 and abs(z-(j+.5)*d)<1e-18
            assert isclose(c["volume_m3"],d**3,rel_tol=1e-12)
            cells[j] += c["density_W_m3"]*d**3
    assert isclose(fsum(cells),power,rel_tol=1e-12)
    first = fsum((i+.5)*d*p for i,p in enumerate(cells))
    assert isclose(first,power*depth[1],rel_tol=1e-12)
    return dict(pupils=groups,power_W=cells,surface_steady_K=first/(area*k))


def series(cells,n):
    # Exact projections of uniform sources and the last 20 nm average.
    values = [0.]*len(times)
    for j in range(n):
        b = (j+.5)*pi/height
        rate = k*b*b/capacity
        def mean(i):
            return (cos(b*i*d)-cos(b*(i+1)*d))/(b*d)
        coefficient = 2*mean(8)*fsum(p*mean(i) for i,p in enumerate(cells) if p)/(height*area*k*b*b)
        for i,t in enumerate(times):
            values[i] += coefficient*(-expm1(-rate*min(t,stop)))*exp(-rate*max(0.,t-stop))
    return values


def network(cells,m):
    n = 9*m
    h = d/m
    g = k*area/h
    on = [v/m for v in cells for _ in range(m)]
    off = [0.]*n
    result = thermal(dict(kind="thermal",integrator="exponential",times_s=times,
        power_W=off,extra_power_W=[on if t<stop else off for t in times[:-1]],
        links=[[i,i+1,g] for i in range(n-1)],capacity_J_K=[area*h*capacity]*n,
        convection=[[0,2*g,bath]],initial_K=[bath]*n))
    delivered = fsum(row["input_J"] for row in result["intervals"])
    assert isclose(delivered,power*stop,rel_tol=1e-8)
    return [fsum(t-bath for t in row[-m:])/m for row in result["history_K"]]


profiles = []
for shares in ([0,1,0],[f,0,1-f]):
    row = configure(shares)
    cells = row["power_W"]
    exact = series(cells,512)
    assert max(abs(x-y) for x,y in zip(exact,series(cells,256)))<1e-7
    histories = [network(cells,m) for m in (1,2,4)]
    errors = [abs(u[3]-exact[3]) for u in histories]
    assert errors[2]<errors[1]<errors[0] and errors[2]<.0006
    row.update(series_K=exact,network_K=histories,endpoint_error_K=errors)
    profiles.append(row)
for key in ("series_K","network_K"):
    a,b = [r[key] if key=="series_K" else r[key][-1] for r in profiles]
    assert b[3]-a[3]>.008 and b[5]-a[5]<0
print(json.dumps(dict(times_s=times,depth_m=depth[1],profiles=profiles)))

# Two shutter averages over the same heating and cooling cycle.
from os_photonics.thermal_gates import bound
import subprocess
import sys

settings = dict(source="synthetic top slab mean",d_m=d,area_m2=area,k_W_mK=k,
                capacity_J_m3K=capacity,stop_s=stop,windows_s=[[3e-9,5e-9],[13e-9,17e-9]],
                offset_s=[-50e-12,50e-12],gain=[.95,1.05],error_K=.0002)
requests = [dict(settings,power_W=r["power_W"]) for r in profiles]
first,second = [json.loads(subprocess.check_output(
    [sys.executable,"-m","os_photonics.thermal_gates"],input=json.dumps(q),text=True))
    for q in requests]
for a,b in zip(first["readings_K"],second["readings_K"]):
    assert max(a[0],b[0]) < min(a[1],b[1])
assert first["ratio"][1]<second["ratio"][0]

# Explicit ambiguity at wider clock uncertainty. Even the full outer
# ranges of these two fixed-clock predictions fit one common reading
# per gate within the stated additive error.
def fixed(q,t,g):
    return bound(**dict(q,offset_s=[t,t],panels=1,gain=[g,g],error_K=0.))

nominal = fixed(requests[0],0.,1.)
mimic = fixed(requests[1],-192.601e-12,1.000214)
for a,b in zip(nominal["readings_K"],mimic["readings_K"]):
    assert max(a[1],b[1])-min(a[0],b[0]) < 2*settings["error_K"]
# Long-on limit for a uniform last sensor slab: temperature at top
# face less the parabolic drop averaged over the final slab.
uniform = bound(**dict(requests[0],power_W=[power]*9,windows_s=[[1.,2.],[3.,4.]],
                      stop_s=5.,offset_s=[0.,0.],gain=[1.,1.],error_K=0.,panels=1))
limit = power/(area*d)*(height**2/2-d**2/6)/k
for lo,hi in uniform["readings_K"]:
    assert lo<limit<hi
print(json.dumps(dict(gates=[first,second],nominal=nominal,mimic=mimic)))
