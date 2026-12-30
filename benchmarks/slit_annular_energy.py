"""Independent annular response energy and dark counts in pilot units."""
from slit_pole_ports import cases,gradient,ports,np
import sys


def extra_frames(rng,N,moment):
    frames = {}
    for p,key in enumerate(("forward","backward")):
        h = (.83+.04*p)*np.exp(1j*(.21-.35*p))
        b = (.28+.02*p)*np.exp(1j*(.57+.83*p))
        v = b+h*moment
        raw = [[int(rng.poisson(N*abs(v+s*r)**2/2+d)) for s,d in ((1,40),(-1,70))]
               for r in (1,1j,-1,-1j)]
        frames[key] = dict(reference=1,events_per_unit=N,counts=raw,saturated=False)
    return frames


def challenge(basis,cubic):
    extra = np.random.default_rng(761272)
    for args,radius,g,N,tag,name,x,force,ready,rng in cases(True,True,"cubic" if cubic else True):
        args["alpha"] = .05/(24 if cubic else 48)
        del args["annular_l1"]
        energy = 1+.45**2/5 if name=="even" else 1+abs(gradient(0))**2/3+.11**2/5
        if cubic:
            energy = 1+.5**2/7
        power,bias = {},{}
        for p,key in enumerate(("forward","backward")):
            rate = N*(.83+.04*p)**2*energy*(1+.8e-6)
            power[key] = dict(count=int(rng.poisson(rate+80)),dark=int(rng.poisson(800)),
                              duration_ratio=10,scale=[N*(1-1e-6),N*(1+1e-6)],
                              matched=True,unsaturated=True,poisson=True,stable_dark=True)
            bias[key] = dict(power[key],count=int(rng.poisson(.984*rate+80)))
        modes = ("energy","moment","bias")
        if basis:
            pilots = [extra_frames(extra,N,(.45j if name=="even" else .11j)/5)]
            modes = ("moment","bias","p2","bias2")
        if cubic:
            pilots = [extra_frames(rng,N,v) for v in (0.,.5j/7)]
            modes = ("p2","bias2","p3","bias3")
        for mode in modes:
            case = dict(args,annular_power=bias if mode.startswith("bias") else power)
            if mode[-1] in "23":
                case["legendre"] = pilots[:int(mode[-1])-1]
            if mode=="energy":
                del case["ramps"]
            result = ports(**case)
            fields = result["annular_energy"].values()
            calibrated = all(f["energy"][0]<=energy<=f["energy"][1] for f in fields)
            if result["status"]!="bounded":
                print(radius,g,N,tag,name,mode,ready,calibrated,result["status"],result.get("reason"))
                continue
            out = result["force"]
            recovered = out["point_disks"]
            covered = all(abs(complex(*recovered[key]["center"])-v)<=recovered[key]["radius"]
                          for key,v in zip(("forward","backward"),x))
            lo,hi = out["conditional_N"]
            print(radius,g,N,tag,name,mode,ready,calibrated,covered,lo<=force<=hi,
                  hi< -1e-28 or lo>1e-28,hi-lo,max(f["l1"] for f in fields),lo,hi,force)


if __name__=="__main__":
    challenge("--basis" in sys.argv,"--cubic" in sys.argv)
