"""Independent absolute drive ratio in a coherent annular force acquisition."""
from slit_annular_energy import extra_frames,cases,gradient,ports,np


def envelope(args,drive,ratio,radius,g,N,tag,name,force,ready,prefix):
    from radial_reference import reference
    settings = dict(args,drive=drive,source="synthetic blinded polar scan")
    del settings["amplitude_tail"]
    t = np.linspace(0,180,257)
    y,u = [reference(532,radius,g,order=L,angles_deg=t,counter=ratio)["amplitude"]
           for L in (16,8)]
    delta = abs(y-u).max()
    tests = [(R,8) for R in (145,170,205,245)]
    if prefix:
        tests = [(R,8) for R in (205,245,300,365)]+[(245,10)]
    for R,L in tests:
        if L!=8:
            delta = abs(y-reference(532,radius,g,order=L,angles_deg=t,counter=ratio)["amplitude"]).max()
        settings["order"] = L
        label = f"{R}.{L}" if prefix else R
        prior = dict(prefix=prefix,radius_max_nm=R,real_min=1.1,imag_max=.2,abs_max=2,source="synthetic envelope")
        result = ports(**settings,radial_envelope=prior)
        if result["status"]!="bounded":
            print(radius,g,N,tag,name,label,ready,result["status"],result.get("reason"))
            continue
        lo,hi = result["force"]["conditional_N"]
        A = result["tail"]["amplitude"]
        print(radius,g,N,tag,name,label,ready,delta<=A+1e-12,lo<=force<=hi,
              hi< -1e-28 or lo>1e-28,hi-lo,A,delta,lo,hi,force)


def independent():
    from radial_reference import reference
    from os_photonics.slit_tail import bound
    for R in (205,245):
        for n in (1.2+.02j,1.9+.04j):
            for g in (-.04,.04):
                def fields(L):
                    return reference(532,R,g,order=L,mean=n,angles_deg=np.linspace(0,180,257))["amplitude"]
                y = fields(16)
                for L in (8,10):
                    out = bound(wavelength_nm=532,counter=[0,1],order=L,prefix=True,
                                radius_max_nm=R,real_min=1.1,imag_max=.2,abs_max=2,source="synthetic")
                    delta = abs(y-fields(L)).max()
                    print(R,n,g,L,delta<=out["amplitude"]+1e-12,delta,out["amplitude"])


def monitored(paired=None,ratio=1j*(1+.0003*np.exp(.61j))):
    anchor = .87*np.exp(-.15j)
    for args,radius,g,N,tag,name,x,force,ready,rng in cases(True,True,True,ratio,paired):
        args["alpha"] = .05/48
        del args["annular_l1"],args["counter"]
        energy = 1+.45**2/5 if name=="even" else 1+abs(gradient(0))**2/3+.11**2/5
        args["annular_power"] = {}
        for p,key in enumerate(("forward","backward")):
            rate = N*(.83+.04*p)**2*energy*(1+.8e-6)
            args["annular_power"][key] = dict(count=int(rng.poisson(rate+80)),dark=int(rng.poisson(800)),
                duration_ratio=10,scale=[N*(1-1e-6),N*(1+1e-6)],
                matched=True,unsaturated=True,poisson=True,stable_dark=True)
        args["legendre"] = [extra_frames(rng,N,(.45j if name=="even" else .11j)/5)]
        def frame(v):
            raw = [[int(rng.poisson(N*abs(v+s*r)**2/2+d)) for s,d in ((1,40),(-1,70))]
                   for r in (1,1j,-1,-1j)]
            return dict(reference=1,events_per_unit=N,counts=raw,saturated=False)
        drive = dict(forward=frame(anchor),reverse=frame(anchor*ratio),source="synthetic drive",
                     matched=True,stationary=True,ideal_steps=True,independent_poisson=True,
                     transfer=1e-6)
        yield args,drive,ratio,radius,g,N,tag,name,x,force,ready


def challenge(blind=False,prefix=False):
    for args,drive,ratio,radius,g,N,tag,name,x,force,ready in monitored():
        if blind:
            envelope(args,drive,ratio,radius,g,N,tag,name,force,ready,prefix)
            continue
        for mode,command in (("nominal",dict(counter=[0,1])),
                             ("prior",dict(counter=[0,1],counter_radius=.0004)),
                             ("monitor",dict(drive=drive))):
            result = ports(**args,**command)
            if result["status"]!="bounded":
                print(radius,g,N,tag,name,mode,ready,result["status"])
                continue
            disk = result.get("drive",dict(center=[0,1],radius=command.get("counter_radius",0.)))
            covered = abs(complex(*disk["center"])-ratio)<=disk["radius"]
            lo,hi = result["force"]["conditional_N"]
            print(radius,g,N,tag,name,mode,ready,covered,lo<=force<=hi,
                  hi< -1e-28 or lo>1e-28,hi-lo,disk["radius"],lo,hi,force)


if __name__=="__main__":
    import sys
    if "--independent" in sys.argv:
        independent()
    else:
        challenge("--envelope" in sys.argv or "--prefix" in sys.argv,"--prefix" in sys.argv)
