"""Known-calibration family diagnostic on the four graded raw acquisitions."""
import sys
import json
from slit_cycle import acquire,fields,BEAM,COMMANDS,np,_json,guide
from slit_counter_witness import nodes
from os_photonics.slit_ports import bound


def challenge(export):
    rng = np.random.default_rng(741145)
    for optics in ((-.11,-.028,.093,-.047,-.023),(.094,.021,-.097,.039,.017)):
        m,y,_,energy = fields(optics,.001,48)
        for N in (10**10,10**12):
            acquisition = acquire(rng,optics,.001,N,y,energy)
            raw = acquisition["slit"]["receiver"]["study"]["readings"]
            study = guide("slit_direction")["example"]["study"]
            del study["correlated"]
            study["readings"] = []
            links = {str(i):"common" for i in range(4)}
            study["offset_links"] = links
            gains = [.993*np.exp(.013j),1.009*np.exp(-.011j),.997*np.exp(.007j),1.006*np.exp(-.009j)]
            for i,((z,t),g,row) in enumerate(zip(COMMANDS,gains,raw)):
                transfer = m[0]*g*(1+1.6e-6*np.exp((-1)**i*.7j))
                ports = dict(frame=row["frame"],steps_deg=[-.32,90.64,179.27,271.12],
                             dark=[40,70],gains=[1,1],transfer=_json(transfer))
                study["readings"].append(dict(group=str(i),counter=_json(z*BEAM),channel="S1",
                                              angle_deg=t,ports=ports))
            for linked in (True,False):
                study["gain_links"] = links if linked else None
                results = []
                for n in (32,48):
                    x,w = nodes(optics,n)
                    samples = [dict(x=float(t),weight=_json(v)) for t,v in zip(x,w)]
                    case = dict(study=study,samples=samples,alpha=.05/4,phases=64,
                                calibrated=True,poisson=True)
                    if export:
                        print(json.dumps(case))
                        return
                    result = bound(**case)
                    errors = [abs(v-complex(*c))/r for v,c,r in zip(y/m[0],result["centers"],result["radii"])]
                    assert max(errors)<=1
                    results.append(result["lower"])
                print(optics[0],N,linked,float(max(errors)),results,
                      "strict exclusion",min(results)>0,"original exclusion",min(results)>study["error"])


if __name__=="__main__":
    challenge("--export" in sys.argv)
