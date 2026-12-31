"""Run outside checkout with the installed package. Optional argument: minimal Python."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
from os_photonics import stack_store as store, stack_reader, yee_stack, yee_current

cmd = [sys.executable,"-BI","-m","os_photonics.stack_store"]
mini = sys.argv[1] if len(sys.argv)>1 else sys.executable


def cli(command, *args, **data):
    return json.loads(subprocess.check_output([*command,*args],input=json.dumps(data).encode()))


case = cli(cmd,"--example")
plane = dict(index=-2,first=[0,0],shape=[4,3])
x = dict(x=[1,0],y=[0,0])
y = dict(x=[0,0],y=[1,0])
mix = dict(x=x,y=y,copy=x,total=dict(x=[1,0],y=[1,0]))
mixtures = [dict(mix,pulse=dict(x=[1,0],y=[0,a])) for a in (1,-1,0)]
with TemporaryDirectory() as tmp:
    src, dest = Path(tmp)/"src", Path(tmp)/"dest"
    store.prepare(src,**case)
    store.resume(src,lines=[2])
    progress = cli(cmd,"resume",src,workers=2)
    print(progress)
    assert progress[2]["status"]=="outside_common_band" and progress[2]["bytes_written"]==0
    reader = [mini,"-BIS",stack_reader.__file__]
    assert cli(reader,"read",src,line=0)==store.read(src,line=0)
    store.register(src,destination=dest,mixtures=mixtures,planes=[plane],tile_shape=[3,2])
    with patch.object(yee_current,"_inputs",side_effect=AssertionError):
        assert store.render(src,destination=dest,lines=[0])[0]["written"]==4
    (dest/"0-0-3-2.tile").unlink()
    assert store.render(src,destination=dest,workers=2)[0]["written"]==1
    audit = store.replay(src,destination=dest,workers=2)
    print(audit)
    assert all(r["matches"] for r in audit)
    direct = [yee_stack.illuminate(bank=store.read(src,line=i)["bank"],
                mixtures=mixtures[i],windows=[plane])["windows"][0] for i in (0,1)]
    ports = dict(x="signal",total="signal",copy="signal")
    joint = cli(cmd,"project",dest,line=0,plane=0,mixture="y",ports=ports)
    assert joint["rank"]==2
    np.testing.assert_allclose(joint["signal"]["coefficients"],[[-.5,0],[1,0],[-.5,0]],atol=1e-11)
    ref = yee_stack.project(window=direct[0]["y"],pitch_nm=50,
            ports={k:direct[0][k][v] for k,v in ports.items()})
    for label in ("signal","reference"):
        for name in ("projected_J_Hz","complement_J_Hz","cross_J_Hz"):
            if name == "cross_J_Hz":
                print(label,name,joint[label][name],ref[label][name],
                      "dense agreement",np.isclose(joint[label][name],ref[label][name],rtol=1e-11,atol=1e-52))
            else:
                np.testing.assert_allclose(joint[label][name],ref[label][name],rtol=1e-11,atol=1e-52)

    freq = 299792458e9/np.array([550,600])
    period = 1/(freq[0]-freq[1])
    params = dict(plane=0,mixture="pulse",weights_Hz=[1e13,2e13,0],
                  gates_s=[[0,period],[1e-15,7e-15]])
    result = cli(reader,"expose",dest,**params)
    assert result == cli([mini,"-BI","-m","os_photonics.stack_store"],"expose",dest,**params)
    print(result)
    assert store.expose(dest,**dict(params,weights_Hz=[1,2,3]))["status"]=="uncovered"
    # Independent midpoint time synthesis in a rotating frame on the full window.
    for label in ("signal","reference"):
        def vector(k):
            d = np.array([p["pulse"][label][k] for p in direct])
            return (d[...,0]+1j*d[...,1]).reshape(2,-1)
        e,h = vector("E_V_s_m"),vector("H_A_s_m")
        for row in result["gates"]:
            a,b = row["gate_s"]
            t = a+(np.arange(4096)+.5)*(b-a)/4096
            w = np.exp(-2j*np.pi*np.outer(t,freq-freq[0]))*params["weights_Hz"][:2]
            ex,ey = (w@e).reshape(len(t),2,-1).transpose(1,0,2)
            hx,hy = (w@h).reshape(len(t),2,-1).transpose(1,0,2)
            energy = 2*(50e-9)**2*(ex*hy.conj()-ey*hx.conj()).real.sum()*(b-a)/len(t)
            np.testing.assert_allclose(energy,row[label]["signed_J"],rtol=1e-8)
        assert abs(result["gates"][0][label]["beat_J"])<1e-38
        assert abs(result["gates"][1][label]["beat_J"])>1e-29

    assert cli(reader,"summary",dest,line=0)["energy"]["y"]["voxel_heat_J_Hz"]>0
    if "--strict" in sys.argv:
        for label in ("signal","reference"):
            np.testing.assert_allclose(joint[label]["cross_J_Hz"],ref[label]["cross_J_Hz"],
                                       rtol=1e-11,atol=1e-52)
    tile = dest/"0-0-0-0.tile"
    saved = tile.read_bytes()
    for wrong in [(dest/"1-0-0-0.tile").read_bytes(),saved+b" "]:
        tile.write_bytes(wrong)
        with np.testing.assert_raises(ValueError):
            store.expose(dest,**params)
