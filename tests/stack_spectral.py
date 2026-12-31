"""Synthetic external spectra with independent dense spatial registration."""
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from os_photonics import stack_experiment, stack_store, stack_templates
from os_photonics.yee_current import _pairs

with TemporaryDirectory() as tmp:
    job = stack_experiment.example()
    run = Path(tmp)/"trial"
    ports, files, fine = {}, {}, {}
    for j,(wave, pitch, phase) in enumerate([(550,20,.2),(650,30,-.6),(500,10,.3),(620,40,.7),
                                           (600,30,.1),(600,20,.4)]):
        key = str(j)
        n = 240//pitch
        x,y = np.indices((n,n))
        data = np.zeros((n,n,2,2),dtype="<c16")
        p = j//2 if j<4 else j-4
        data[:,:,0,p] = 1.+.04*x+1j*(.1*y+.3*j)
        data[:,:,1,1-p] = (-1)**p*data[:,:,0,p]/377
        path = Path(tmp)/key
        path.write_bytes(data.tobytes())
        files[key] = path
        ports[key] = dict(shape=[n,n],lower_nm=[0,0],pitch_nm=[pitch,pitch],index=14,
            wavelength_nm=wave,source="synthetic",phase="exp(-iwt)",basis=["x","y"],
            phase_rad=phase,sha256=sha256(data.tobytes()).hexdigest())
        fine[key] = np.repeat(np.repeat(data,pitch//10,0),pitch//10,1)*np.exp(1j*phase)
    args = dict(lines=[1,0],plane=0,mixture="p",ports=ports,strip_cells=2,
                modes=dict(x=["0","1"],y=["3","2"]),
                holdouts=[dict(line=1,samples=dict(x="4",y="5"))])
    step = dict(id="probe",receiver="camera",call="stack_templates.spectrum",
                templates={k:k for k in files},arguments=args)
    job["analysis"]["steps"].append(step)
    out = stack_experiment.bound(run,files,**job)
    rows = out["analysis"]["results"]["probe"]["results"]
    assert [r["line"] for r in rows] == [1,0]
    for row,wave in zip(rows,[600,550]):
        dense = {}
        for mode,(i,k) in args["modes"].items():
            a,b = [1/ports[key]["wavelength_nm"] for key in (i,k)]
            t = (1/wave-a)/(b-a)
            e,h = ((1-t)*fine[i]+t*fine[k]).transpose(2,3,0,1)
            dense[mode] = dict(ports[i],pitch_nm=[10,10],phase_rad=0,wavelength_nm=wave,
                               E_V_s_m=_pairs(e),H_A_s_m=_pairs(h))
        ref = stack_store.external(run/"camera",line=row["line"],plane=0,mixture="p",ports=dense)
        assert row["rank"] == ref["rank"] == 2
        for arm in ("signal","reference"):
            for key in ("coefficients","projected_J_Hz","complement_J_Hz"):
                np.testing.assert_allclose(row[arm][key],ref[arm][key],rtol=1e-10)
        print(wave,row["weights"],row["signal"]["projected_J_Hz"])
    hold = rows[0]["holdout"]
    delta = hold["projected_delta_J_Hz"]["signal"]
    assert delta != 0 and "holdout" not in rows[1]
    print("held delta",delta)
    assert stack_experiment.replay(run,files)["matches"]
    with np.testing.assert_raises_regex(ValueError,"distinct held"):
        stack_templates.spectrum(run/"camera",files=files,**dict(args,
            holdouts=[dict(line=0,samples=dict(x="0",y="5"))]))
    ports["1"]["wavelength_nm"] = 590
    with np.testing.assert_raises_regex(ValueError,"extrapolate"):
        stack_templates.spectrum(run/"camera",files=files,**args)
