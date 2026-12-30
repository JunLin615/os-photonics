"""Joint pole, original cycle and force checks across four illuminations."""
import json
import sys
from slit_pair_force import challenge
from os_photonics.slit_common import compare


def groups():
    rows = {}
    def collect(i,g,N,ready,x,f,case):
        rows.setdefault((g,N),[]).append((i,ready,x,f,case))
    challenge(predict=True,collect=collect)
    for (g,N),batch in rows.items():
        family = batch[0][-1]["family"]
        assert all(case["family"]==family for *_,case in batch)
        yield g,N,batch,dict(family=family,matched=True,alpha=.05,
                             direct=[case["direct"] for *_,case in batch],
                             pole_error=1e-4+1e-7,force_error_N=0.,force_scale_per_N=1e18)


if __name__=="__main__":
    for g,N,batch,case in groups():
        if "--export" in sys.argv:
            print(json.dumps(case))
            break
        result = compare(**case)
        for (i,ready,x,f,_),single,raw in zip(batch,result["individual"],result["direct"]):
            force = raw["force"]
            poles = force["point_disks"]
            covered = all(abs(complex(*poles[k]["center"])-v)<=poles[k]["radius"]
                          for k,v in zip(("forward","backward"),x))
            a,b = force["conditional_N"]
            print(g,N,i,ready,covered,a<=f<=b,single["signed_lower"])
        print(g,N,result["status"],*[result[k]["signed_lower"] for k in
                                     ("poles","with_projection","with_force")])
