"""Use two installed Python environments to audit a dispersive substrate map."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from os_photonics import stack_store as s, workflow

with TemporaryDirectory() as tmp:
    root = Path(tmp)
    src, dst = root/"bank", root/"map"
    a = [dict(epsilon_r=[3,.3],cells=3),dict(epsilon_r=[1.8,.2],cells=2),dict(epsilon_r=2)]
    b = [dict(epsilon_r=[3.1,.2],cells=3),dict(epsilon_r=[1.7,.3],cells=2),dict(epsilon_r=2.1)]
    case = dict(s.example()["case"],support="passive",layers=a)
    print(s.write(src,case=case,wavelengths_nm=[550,600],layers_by_line=[a,b],workers=2))
    s.register(src,destination=dst,mixtures=[dict(p=dict(x=[1,0],y=[0,1]))]*2,
               planes=[dict(index=14,first=[0,0],shape=[3,3])],tile_shape=[2,2])
    print(s.render(src,destination=dst,workers=2))
    for i, layers in enumerate((a,b)):
        summary = s.summary(dst,line=i)
        assert summary["layers"]==layers
        energy = summary["energy"]["p"]
        assert min(energy["layer_heat_J_Hz"]) > 0 and energy["guided_J_Hz"]==0
        print(energy)
    result = s.expose(dst,plane=0,mixture="p",weights_Hz=[1e13,2e13],gates_s=[[1e-15,7e-15]])
    gate = dict(plane=0,mixture="p",weights_Hz=[1e13,2e13],gates_s=[[1e-15,7e-15]])
    job = dict(steps=[dict(id="pulse",call="stack_store.expose",receiver="camera",arguments=gate),
                      dict(id="first",call="stack_store.summary",receiver="camera",arguments=dict(line=0))])
    try:
        workflow.solve(**job)
    except ValueError:
        pass
    else:
        raise AssertionError("accepted an unbound map")
    bound = workflow.bound(dict(camera=dst),**job)["results"]
    assert bound["pulse"]==result
    assert bound["first"]==s.summary(dst,line=0)
    if len(sys.argv)>2:
        check = subprocess.check_output([sys.argv[2],"-BI","-m","os_photonics.workflow",
                     "--receivers",json.dumps(dict(camera=str(dst)))],input=json.dumps(job).encode())
        assert json.loads(check)["results"]==bound
    print(result)
    assert result["gates"][0]["signal"]["signed_J"] > 0
    python = sys.argv[1] if len(sys.argv)>1 else sys.executable
    run = subprocess.run([python,"-BI","-m","os_photonics.stack_store","replay",src],
                         input=json.dumps(dict(destination=str(dst))),text=True,stdout=subprocess.PIPE)
    print(run.stdout)
    run.check_returncode()
