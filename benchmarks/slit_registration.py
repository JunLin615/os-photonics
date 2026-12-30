"""Excluded transfer radii and calibrated witnesses on the same reduced data."""
from slit_common import groups
from slit_transfer_witness import trial, BEAMS
from os_photonics.slit_common import registration_limit


if __name__=="__main__":
    z = 1j*BEAMS[1j]
    witnesses = {g:trial(g,minimal=True) for g in (.001,0)}
    for g,row in witnesses.items():
        print(g,row)
    for g,N,batch,case in groups():
        for phases in (32,64):
            labels = [dict(forward="all",backward="all") for _ in batch]
            result = registration_limit(**case,steps=10,phases=phases,
                                        pole_transfer=dict(radius=.001,labels=labels))
            covered = True
            for (i,ready,x,_,_),raw in zip(batch,result["direct"]):
                ratio = [z,-z,.6+.3j,-.4-.6j][i]
                disk = raw["drive"]
                covered &= ready and abs(ratio-complex(*disk["center"]))<=disk["radius"]
                for k,v in zip(("forward","backward"),x):
                    disk = raw["force"]["point_disks"][k]
                    covered &= abs(v-complex(*disk["center"]))<=disk["radius"]
            low = result["excluded_through"]
            high = witnesses[g]["radius"] if covered else None
            print(g,N,phases,covered,low,high)
            if low is not None and high is not None:
                assert low<high
