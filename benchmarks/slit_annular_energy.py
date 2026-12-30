"""Independent annular response energy and dark counts in pilot units."""
from slit_pole_ports import cases,gradient,ports


def challenge():
    for args,radius,g,N,tag,name,x,force,ready,rng in cases(True,True,True):
        args["alpha"] = .05/48
        del args["annular_l1"]
        energy = 1+.45**2/5 if name=="even" else 1+abs(gradient(0))**2/3+.11**2/5
        power,bias = {},{}
        for p,key in enumerate(("forward","backward")):
            rate = N*(.83+.04*p)**2*energy*(1+.8e-6)
            power[key] = dict(count=int(rng.poisson(rate+80)),dark=int(rng.poisson(800)),
                              duration_ratio=10,scale=[N*(1-1e-6),N*(1+1e-6)],
                              matched=True,unsaturated=True,poisson=True,stable_dark=True)
            bias[key] = dict(power[key],count=int(rng.poisson(.984*rate+80)))
        for mode in ("energy","moment","bias"):
            case = dict(args,annular_power=bias if mode=="bias" else power)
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
    challenge()
