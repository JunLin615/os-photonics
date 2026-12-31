"""Independent finite time quadrature for two nonorthogonal synthetic channels."""
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from os_photonics import stack_experiment, stack_templates

with TemporaryDirectory() as tmp:
    job = stack_experiment.example()
    run = Path(tmp)/"trial"
    files, ports = {}, {}
    modes = dict(x=["a","b"], oblique=["c","d"])
    polarization = np.array([[1.,0.],[.6,.8j]])
    phases = [.3,-1.2,.6,2.]
    for j,k in enumerate("abcd"):
        pitch = [10,20,30,40][j]
        n = 240//pitch
        x,y = polarization[j//2]
        data = np.empty((n,n,2,2),dtype="<c16")
        data[:] = [[x,y],[-y/377,x/377]]
        data *= np.exp(1j*phases[j])
        files[k] = Path(tmp)/k
        files[k].write_bytes(data.tobytes())
        ports[k] = dict(shape=[n,n],lower_nm=[0,0],pitch_nm=[pitch,pitch],index=14,
            wavelength_nm=[500,650][j%2],source="synthetic",phase="exp(-iwt)",basis=["x","y"],
            phase_rad=0.,sha256=sha256(data.tobytes()).hexdigest())
    weights = [1e13,2e13]
    gates = [[0.,8e-15],[3e-15,12e-15]]
    args = dict(lines=[0,1],plane=0,mixture="p",ports=ports,strip_cells=2,
                modes=modes,min_overlap=.8,exposure=dict(weights_Hz=weights,gates_s=gates))
    step = dict(id="channels",receiver="camera",call="stack_templates.spectrum",
                templates={k:k for k in files},arguments=args)
    job["analysis"]["steps"].append(step)
    out = stack_experiment.bound(run,files,**job)["analysis"]["results"]["channels"]
    assert stack_experiment.replay(run,files)["matches"]
    for i,key in enumerate(modes):
        correction = out["transport"][key][0]["correction_rad"]
        np.testing.assert_allclose(correction,phases[2*i]-phases[2*i+1])
    pitch = job["spec"]["case"]["pitch_nm"]
    area = (3*pitch*1e-9)**2
    for arm in ("signal","reference"):
        field = []
        for r in out["results"]:
            coeff = np.array(r[arm]["coefficients"])@[1,1j]
            field.append((coeff*np.exp(1j*np.array(phases[::2])))@polarization)
        nodes,w = np.polynomial.legendre.leggauss(32)
        for (a,b),gate in zip(gates,out["exposure"]["gates"]):
            t = .5*((b-a)*nodes+a+b)
            phase = np.exp(-2j*np.pi*299792458e9*t[:,None]/[550,600])
            energy = w@(abs((phase*weights)@field)**2).sum(axis=1)*(b-a)*area/377
            item = gate[arm]
            assert item["interference_J"] and item["beat_J"]
            np.testing.assert_allclose([item["signed_J"],np.sum(item["by_mode_pair_J"]),
                item["single_J"]+item["interference_J"]+item["beat_J"]],energy,rtol=2e-12)
            print(arm,energy,item["interference_J"],item["beat_J"])
    with np.testing.assert_raises_regex(ValueError,"phase overlap"):
        stack_templates.spectrum(run/"camera",files=files,**dict(args,modes=dict(
            x=["a","d"],oblique=["c","b"])))

    # The second pair is swapped and independently phased. On this
    # common subspace transport must reproduce the first pair exactly.
    spec = dict(args,modes=dict(x=["a","d"],oblique=["c","b"]),
                subspaces=[["x","oblique"]])
    transported = stack_templates.spectrum(run/"camera",files=files,**spec)
    trace = transported["subspaces"][0]["steps"][0]
    np.testing.assert_allclose(trace["principal_cosines"],1.)
    transform = np.array(trace["transform"])@[1,1j]
    np.testing.assert_allclose(transform,[[0,np.exp(1j*(phases[2]-phases[3]))],
                                         [np.exp(1j*(phases[0]-phases[1])),0]],atol=1e-13)
    for old,new in zip(out["exposure"]["gates"],transported["exposure"]["gates"]):
        for arm in ("signal","reference"):
            np.testing.assert_allclose(new[arm]["by_mode_pair_J"],old[arm]["by_mode_pair_J"],
                                       rtol=1e-10,atol=1e-40)
    print("principal",trace["principal_cosines"])
    with np.testing.assert_raises_regex(ValueError,"rank"):
        stack_templates.spectrum(run/"camera",files={**files,"d":files["b"]},
            **dict(spec,ports={**ports,"d":ports["b"]}))

    # A spectral order reversal between samples forces a common group.
    # Held data have no eigenvalue and cannot enter registration.
    training = {k:dict(ports[k],n_eff=n) for k,n in zip("abcd",[1.4,1.4,1.6,1.6])}
    raw = dict(args,modes=spec["modes"],ports=training,neff_gap=.001)
    for k,base in zip("ef","ac"):
        j = "ef".index(k)
        x,y = polarization[j]*np.exp(1j*phases[2*j])
        held = np.empty((5,5,2,2),dtype="<c16")
        held[:] = [[x,y],[-y/377,x/377]]
        files[k] = Path(tmp)/k
        files[k].write_bytes(held.tobytes())
        training[k] = dict(ports[base],wavelength_nm=550,shape=[5,5],pitch_nm=[48,48],
                           sha256=sha256(held.tobytes()).hexdigest())
    raw["holdouts"] = [dict(line=0,samples=dict(x="e",oblique="f"))]
    auto = stack_templates.spectrum(run/"camera",files=files,**raw)
    assert auto["subspaces"]==transported["subspaces"]
    ungrouped = {k:dict(v) for k,v in training.items()}
    ungrouped["b"]["n_eff"],ungrouped["d"]["n_eff"] = 1.6,1.4
    with np.testing.assert_raises_regex(ValueError,"principal overlap"):
        stack_templates.spectrum(run/"camera",files=files,**dict(raw,ports=ungrouped))
    assert auto["group_edges"]==[dict(pair=["x","oblique"],close_nm=[],reversals_nm=[[500,650]])]
    row = auto["results"][0]
    for arm in ("signal","reference"):
        np.testing.assert_allclose(row[arm]["coefficients"],row["holdout"]["direct"][arm]["coefficients"],
                                   atol=1e-25,rtol=1e-10)
    training["e"]["n_eff"] = 100
    assert stack_templates.spectrum(run/"camera",files=files,**raw)["subspaces"]==auto["subspaces"]
    with np.testing.assert_raises_regex(ValueError,"explicit"):
        stack_templates.spectrum(run/"camera",files=files,**dict(raw,subspaces=spec["subspaces"]))
    # Transitive closure across different near degeneracies.
    samples = {k:dict(wavelength_nm=500+10*(i%2),n_eff=n)
               for i,(k,n) in enumerate(zip("abcdef",[1,1,1.001,1.5,2,1.501]))}
    groups,links = stack_templates._clusters(samples,dict(u=["b","a"],v=["c","d"],w=["e","f"]),.002)
    assert groups==[["u","v","w"]] and len(links)==2
