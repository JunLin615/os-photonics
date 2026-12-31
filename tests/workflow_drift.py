"""Native discovery and dynamic calibration, independent Airy path convolution."""
import json
import subprocess
import sys
import numpy as np
from scipy.integrate import quad
from os_photonics import workflow, space_feedback, film_lots

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
raw = subprocess.check_output(cmd+["--example","drift"])
job = json.loads(raw)
assert job==workflow.example("drift")
out = json.loads(subprocess.check_output(cmd,input=raw))["results"]
channels = job["steps"][0]["arguments"]["channels"]
assert all("branches" not in c for c in channels)
assert all(len(c["branches"])==2 and c["discovery"][0]["terminals"] for c in out["channels"])
report = out["study"]["report"]
assert report["status"]=="conditional" and out["study"]["spent"]==3
study = job["steps"][1]["arguments"]["study"]
case = study["exposures"]["assembled"]
bench = dict(comb=out["channels"],windows=[dict(modes=c[k]) for c in channels for k in ("launch","collect")])
# First Cartesian vertex has mean, slope and reference coordinates all -1.
film = dict(case["film"],process=dict(batch=dict(scale=.975),west=dict(scale=.995),
                                      east=dict(scale=.955)),bath_shift_K=0.)
trajectory = space_feedback.solve(film=film,**dict(case["feedback"],bench=bench))
assert trajectory["status"]=="converged"
times = [h["time_s"] for h in trajectory["history"]]
fields = np.array([h["bench"]["emitted"] for h in trajectory["history"]])@[1,1j]
paths = []
cuts = []
for j,wave in enumerate((600,603)):
    n = 1200/wave
    r = (n-1)/(n+1)
    for order in (1,3):
        delay = (.048+.012*order*2*n)/299792458000.
        cuts.extend(t+delay for t in [0,*times])
        amp = .8*(-1j)**j*(1-r*r)*r**(order-1)*np.exp(2j*np.pi*(.048+.012*order*n)*1e6/wave)
        paths.append((j,delay,amp))

waves = np.array([600,603])
f = 299792458e9/waves
factor = np.sqrt([2.,.5])*np.exp(1j*np.array([0.,.8]))*[1,1+.9*(-.03+.05j)]
tau = 1e-13


def currents(t,standard):
    z = np.array([.04,.03j]) if standard else np.zeros(2,complex)
    if not standard:
        for j,delay,amp in paths:
            if t>=delay:
                z[j] += amp*np.interp(t-delay,times,fields[:,4*j])
    return abs(np.sum(z*factor*np.exp(-2j*np.pi*(f-f[0])*t)))**2+1e-7


for row in study["records"][-2:]:
    a,b = row["gate_s"]
    for standard in (False,True):
        def weighted(t):
            return currents(t,standard)*(np.exp((t-max(t,a))/tau)-np.exp((t-b)/tau))
        q = quad(weighted,0,b,points=[a,*cuts],epsabs=1e-30)[0]
        q += 2e-6*tau*(np.exp(-a/tau)-np.exp(-b/tau))
        if standard:
            anchor = dict(clock_s=180,gate_s=[a,b],signal=dict(plane="shared",
                wavelengths_nm=[600,603],projected_sqrt_W=[[.04,0],[0,.03]]))
            curve = dict(clock_s=[0,200],re0=1.,im0=0.,re1=.97,im1=.05)
            got = film_lots._comb_anchor(study["models"]["D"],anchor,dict(lo=curve))*(b-a)
        else:
            node = report["tables"][row["id"]]["comb_nodes"][0]
            got = node["charge_C"]
            assert node["unfiltered"]["charge_C"]!=got
            print(row["id"],report["bands"][row["id"]]["charge_C"],got,q)
        np.testing.assert_allclose(got,q,rtol=1e-10)
