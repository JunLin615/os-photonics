"""Independent calibrated difference-port counts for full-slit masks."""
from slit_mask_budget import recordings,ports,np


def challenge():
    rng = np.random.default_rng(761297)
    for args,bounds,method,tag,good,ratio,x,force in recordings():
        if method!="designed":
            continue
        for scale in (1e13,1e16):
            frames = []
            for v in bounds:
                mu = scale*(1+.8e-6)*(.8*v-4e-8)**2
                frames.append(dict(count=int(rng.poisson(mu+80)),dark=int(rng.poisson(800)),
                                   duration_ratio=10,scale=[scale*(1-1e-6),scale*(1+1e-6)],
                                   matched=True,unsaturated=True,poisson=True,stable_dark=True))
            for mode,transfer in (("matched",5e-8),("ignore",0.),("broad",1e-5)):
                monitor = dict(frames=frames,transfer=[transfer]*3,common_masks=True,
                               source="synthetic difference ports")
                result = ports(**args,mask_monitor=monitor)
                prefix = (*tag[:4],scale,mode,good)
                if result["status"]!="bounded":
                    print(*prefix,result["status"],result.get("reason"))
                    continue
                limits = result["mask_monitor"]["pixel_masks"]
                calibrated = all(.8*v<=u for u,v in zip(limits,bounds))
                out = result["force"]
                poles = out["point_disks"]
                covered = all(abs(complex(*poles[key]["center"])-v)<=poles[key]["radius"]
                              for key,v in zip(("forward","backward"),x))
                lo,hi = out["conditional_N"]
                print(*prefix,calibrated,covered,lo<=force<=hi,
                      hi< -1e-28 or lo>1e-28,hi-lo,*limits,lo,hi,force)


if __name__=="__main__":
    challenge()
