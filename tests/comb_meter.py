"""Native synthetic balanced readout, independent quadrature over a delayed comb."""
from copy import deepcopy
import json
import subprocess
import sys
import numpy as np
from scipy.integrate import quad
from os_photonics import comb_meter, workflow, space_comb

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
raw = subprocess.check_output(cmd+["--example","balanced"])
job = json.loads(raw)
assert workflow.example("balanced")==job
result = json.loads(subprocess.check_output(cmd,input=raw))["results"]
assert result["feedback"]=="converged"
job["outputs"].update(bench={"$result":["plate"]},history={"$result":["hot","history"]})
data = workflow.solve(**job)["results"]
assert result["meter"]==data["meter"]
meter = data["meter"]
cal = meter["meter"]
q = np.array(meter["charge_C"])
dt = np.diff(meter["gates_s"]).ravel()
np.testing.assert_allclose(cal["reading_C"],1.2*q+1e-6*dt)
args = deepcopy(job["steps"][-1]["arguments"])
args.update(feedback_status="converged",bench=data["bench"],history=data["history"])
args["calibration"]["standards"][-1]["reading_A"] += .01
held = comb_meter.detect(**args)["meter"]
np.testing.assert_allclose(held["held_residual_A"],[.01])
assert held["reading_C"]==cal["reading_C"]
A = np.array([[0,1],[.001,1],[-.001,1]])
H = np.column_stack((q,dt))
P = np.linalg.inv(A.T@np.linalg.inv(args["calibration"]["covariance_A2"])@A)
np.testing.assert_allclose(cal["covariance_C2"],H@P@H.T)
times = np.array([h["time_s"] for h in data["history"]])
fields = np.array([h["bench"]["emitted"] for h in data["history"]])@[1,1j]
print("balanced C",q,cal["reading_C"])
for name,c in args["contacts"].items():
    def light(t):
        total = 0j
        for j,channel in enumerate(data["bench"]["comb"]):
            wave = channel["wavelength_nm"]
            v = np.array(c["analyzers"][j])@[1,1j]
            for tap in channel["taps"]:
                s = t-tap["delay_s"]
                if s>=0:
                    source = [np.interp(s,times,z) for z in fields[:,4*j:4*j+2].T]
                    out = (np.array(tap["matrix"])[2:]@[1,1j])@source
                    total += (np.vdot(v,out)*np.sqrt(c["response"]["A_W"][j])
                              *np.exp(1j*(.8*j-2*np.pi*299792458e9*t/wave)))
        return abs(total)**2+c["dark_A"]
    cuts = [t+tap["delay_s"] for channel in data["bench"]["comb"]
            for tap in channel["taps"] for t in [0,*times]]
    for (a,b),got in zip(args["gates_s"],meter["contacts"][name]["charge_C"]):
        tau = c["tau_s"]
        def weighted(t):
            return light(t)*(np.exp((t-max(a,t))/tau)-np.exp((t-b)/tau))
        ref = quad(weighted,0,b,points=[a,*cuts],epsabs=1e-32)[0]
        ref += c["initial_A"]*tau*(np.exp(-a/tau)-np.exp(-b/tau))
        np.testing.assert_allclose(got,ref,rtol=1e-10)
    c.update(tau_s=0,dark_A=0,response=dict(c["response"],A_W=[1,1],phase_rad=[0,0]))
ref = space_comb.gates(bench=data["bench"],history=data["history"],
        windows=[dict(gate_s=g,analyzers=args["contacts"]["plus"]["analyzers"]) for g in args["gates_s"]])
np.testing.assert_allclose(comb_meter.detect(**args)["contacts"]["plus"]["charge_C"],
                           [r["energy_J"] for r in ref],rtol=1e-11)
for tau in [1e-9,1.,1e9]:
    i,q = comb_meter._advance(np.zeros((1,1)),np.ones((2,1)),1.,1.,tau,0.,0.)
    np.testing.assert_allclose(q,5e-10 if tau==1e9 else 1+tau*np.expm1(-1/tau),rtol=1e-9)
