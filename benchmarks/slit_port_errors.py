"""Fresh raw port acquisitions with calibrated bounded systematics."""
import sys
from slit_ports import fields,BEAM,COMMANDS,np,_json,guide,nodes,bound


def challenge(shared=False,held=False):
    rng = np.random.default_rng(741168 if held else 741166)
    profiles = ((-.11,-.028,.093,-.047,-.023),(.094,.021,-.097,.039,.017))
    if held:
        profiles = ((.121,.031,-.088,.036,.026),(-.091,-.036,.101,-.033,-.019))
    for optics in profiles:
        m,y,_,_ = fields(optics,.001,48)
        for e in ((2e-6,5e-6) if held else (1e-7,2e-6)):
            study = guide("slit_direction")["example"]["study"]
            del study["correlated"]
            links = {str(i):"common" for i in range(4)}
            study.update(offset_links=links,gain_links=links,readings=[])
            gains = [.993*np.exp(.013j),1.009*np.exp(-.011j),.997*np.exp(.007j),1.006*np.exp(-.009j)]
            steps = [-.32,90.64,179.27,271.12]
            for i,((z,t),g,v) in enumerate(zip(COMMANDS,gains,y)):
                factor = g*(1+1.6e-6*np.exp((-1)**i*.7j))
                value = v*factor*(1+.8j*e)
                counts = []
                for j,angle in enumerate(steps):
                    ref = 2*(1-.6*e)*np.exp(1j*(np.deg2rad(angle)+(-1)**j*.9*e))
                    counts.append([int(rng.poisson(1e12*(1+s*.7*e)*abs(value+s*ref)**2/2+d))
                                   for s,d in ((1,41),(-1,68))])
                frame = dict(reference=2,events_per_unit=10**12,counts=counts,saturated=False)
                uncertainty = dict(transfer=e,gain=e,reference=e,step_rad=e,dark=2)
                ports = dict(frame=frame,steps_deg=steps,dark=[40,70],gains=[1,1],
                             transfer=_json(m[0]*factor),uncertainty=uncertainty)
                study["readings"].append(dict(group=str(i),counter=_json(z*BEAM),channel="S1",
                                              angle_deg=t,ports=ports))
            for option in (False,True):
                all_steps = shared or option
                for row in study["readings"]:
                    row["ports"]["all_steps"] = all_steps
                lower = []
                for n in (32,48):
                    x,w = nodes(optics,n)
                    samples = [dict(x=float(t),weight=_json(v)) for t,v in zip(x,w)]
                    result = bound(study=study,samples=samples,alpha=.05/4,phases=64,
                                   calibrated=True,poisson=True,shared_reference=shared and option,
                                   correlated=shared and option)
                    errors = [abs(v-complex(*c))/r for v,c,r in zip(y/m[0],result["centers"],result["radii"])]
                    lower.append(result["lower"])
                print(optics[0],e,option,"costs",result["angular_cost"],result["port_cost"],"covered",max(errors)<=1,"radius",max(result["radii"]),
                      lower,"strict",min(lower)>0,"original",min(lower)>study["error"])


if __name__=="__main__":
    challenge("--shared" in sys.argv or "--held" in sys.argv,"--held" in sys.argv)
