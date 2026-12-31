"""Installed synthetic camera. Optional first argument is minimal Python."""
import json
from hashlib import sha256
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
from scipy.integrate import quad
from os_photonics import stack_experiment, stack_store as s, stack_reader, yee_stack

mini = sys.argv[1] if len(sys.argv)>1 else sys.executable
cmd = [sys.executable,"-BI","-m","os_photonics.stack_experiment"]


def invoke(command, data):
    return json.loads(subprocess.check_output(command,input=json.dumps(data).encode()))


def unpack(data):
    x = np.array(data)
    return x[...,0]+1j*x[...,1]


def pack(x):
    return np.stack([x.real,x.imag],axis=-1).tolist()


with TemporaryDirectory() as tmp:
    root = Path(tmp)/"test"
    job = json.loads(subprocess.check_output(cmd+["--example"]))
    assert job==stack_experiment.example()
    result = invoke(cmd+[root],job)["analysis"]["results"]
    camera,bank = root/"camera",root/"bank"
    assert json.loads((root/"request.json").read_text())==dict(job,workers=1)
    steps = job["analysis"]["steps"]
    for step,action in zip(steps,["detect","heat"]):
        assert invoke([mini,"-BIS",stack_reader.__file__,action,camera],step["arguments"])==result[step["id"]]
    assert invoke([mini,"-BI","-m","os_photonics.workflow","--receivers",json.dumps(dict(camera=str(camera)))],
                  dict(steps=steps[:2]))["results"]=={k:result[k] for k in ("readout","loss")}
    heat = result["loss"]
    assert heat["unmapped_W"]==0
    for i,band in heat["bands"].items():
        energy = s.summary(camera,line=int(i))["energy"]["p"]
        incident = energy["substrate_cone_J_Hz"]+energy["substrate_supercritical_J_Hz"]
        depth = sum(band["absorbed_W"][k] for k in ("depth.0","depth.1","tail"))
        np.testing.assert_allclose(depth,incident*heat["weights_Hz"][int(i)]*heat["repetition_Hz"],rtol=1e-13)
    rise = sum(np.cumsum(heat["power_W"][:3])/np.array([1e-9,2e-9,3e-9]))
    thermal = result["support"]["thermal"]
    np.testing.assert_allclose(thermal["temperature_K"][0]-300,rise,rtol=1e-6)
    print("heat W, rise K, residual W",heat["absorbed_W"],rise,thermal["residual_W"])
    partial = s.heat(camera,**dict(steps[1]["arguments"],fractions={"voxel":[.5,0,0,0]}))
    assert partial["unmapped_W"]>0
    np.testing.assert_allclose(sum(partial["power_W"])+partial["unmapped_W"],heat["absorbed_W"])
    # Independent time synthesis on unblocked windows and direct convolution.
    maps = job["mapping"]
    direct = [yee_stack.illuminate(bank=s.read(bank,line=i)["bank"],mixtures=m,
                                  windows=maps["planes"])["windows"] for i,m in enumerate(maps["mixtures"])]
    waves = np.array(job["spec"]["wavelengths_nm"])
    f = 299792458e9/waves
    params = steps[0]["arguments"]
    for gate in result["readout"]["gates"]:
        a,b = gate["gate_s"]
        for name,c in params["contacts"].items():
            def vector(field):
                return sum((unpack(path["amplitude"])*np.exp(2j*np.pi*np.array(path["opl_nm"])/waves))
                           [:,None,None,None]*np.array([unpack(d[path["plane"]]["p"][path["field"]][field])
                                                        for d in direct]) for path in c["paths"])
            e,h = vector("E_V_s_m"),vector("H_A_s_m")
            def current(t):
                factor = np.exp(-2j*np.pi*(f-f[0])*t)*params["weights_Hz"]
                ex,ey = np.einsum("i,ijkl->jkl",factor,e)
                hx,hy = np.einsum("i,ijkl->jkl",factor,h)
                return 2*(50e-9)**2*(ex*hy.conj()-ey*hx.conj()).real.sum()*c["A_W"]+c["dark_A"]
            def kernel(t):
                return current(t)*(np.exp((t-max(t,a))/c["tau_s"])-np.exp((t-b)/c["tau_s"]))
            charge = quad(kernel,0,b,points=[a],epsabs=1e-38)[0]
            got = gate["contacts"][name]["charge_C"]
            np.testing.assert_allclose(got,charge,rtol=1e-11)
            print(name,a,b,got,charge)
    # Exact rectangular overlap compared to a 10 nm common grid.
    fields = direct[0][0]["p"]
    port = dict(wavelength_nm=550,index=14,source="synthetic",basis=["x","y"],phase="exp(-iwt)",
                phase_rad=.7,pitch_nm=[30,40],lower_nm=[0,0])
    x = np.arange(20).reshape(5,4)*.01+1j
    y = np.zeros_like(x)
    port.update(E_V_s_m=pack(np.stack((x,y))),H_A_s_m=pack(np.stack((y,x/377))))
    args = dict(ports={"a":port},mixture="p",line=0,plane=0)
    got = invoke([sys.executable,"-BI","-m","os_photonics.stack_store","external",camera],args)
    def expand(d,m,n,phase):
        return {k:pack(np.repeat(np.repeat(unpack(d[k]),m,axis=1),n,axis=2)[:,:15,:15]*phase)
                for k in ("E_V_s_m","H_A_s_m")}
    w = dict(shape=[15,15],**{k:expand(fields[k],5,5,1) for k in ("signal","reference")})
    ref = yee_stack.project(window=w,pitch_nm=10,ports={"a":expand(port,3,4,np.exp(.7j))})
    for k in ("signal","reference"):
        for q in ("coefficients","projected_J_Hz","complement_J_Hz"):
            np.testing.assert_allclose(got[k][q],ref[k][q],rtol=1e-11)
    with np.testing.assert_raises(ValueError):
        s.external(camera,**dict(args,ports={"a":dict(port,lower_nm=[1,0])}))
    # Use a digest-valid numerical discrepancy and a separate damaged record.
    path = camera/"0-0-0-0.tile"
    d = json.loads(path.read_bytes().split(b"\n",1)[1])
    d["fields"]["p"]["signal"]["E_V_s_m"][0][0][0][1] += .25
    raw = json.dumps(d).encode()
    path.write_bytes(sha256(raw).hexdigest().encode()+b"\n"+raw)
    (camera/"0-0-0-2.tile").write_bytes(b"bad")
    replay = dict(destination=camera,lines=[0])
    assert s.replay(bank,blocks=[2],**replay)[0]["matches"]
    row = s.replay(bank,**replay)[0]
    assert row["changed_tiles"]==2 and not row["matches"]
    assert row["diagnostics"][0]["E_V_s_m"]["max_abs"]==.25
    print(row)
