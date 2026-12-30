"""Synthetic discontinuous pupil with matched intensity and independent dark."""
import json
import sys
from slit_centers import acquisition,np,solve
from radial_reference import reference


def response(optics,x):
    b,t,q,r,p = optics
    return .94*(1+b*x)*np.exp(1j*(.07+x*(t+x*(q+r*x))+p*np.sign(x-.25)))


def continuous(optics,gradient,order,beam=(1+8e-6)*np.exp(-1j*np.deg2rad(.0008))):
    u,w = np.polynomial.legendre.leggauss(order)
    x = np.concatenate([.625*u-.375,.375*u+.625])
    weight = np.concatenate([.625*w,.375*w])/2
    field = response(optics,x)
    moments = np.array([(weight*field)@(x**j) for j in range(3)])
    obs = []
    for sign in (1,-1):
        z = sign*1j*beam
        ref = reference(532,142.08,gradient,counter=z,angles_deg=90+.5*x,order=14)
        obs.extend((weight*field)@ref["amplitude"])
        if sign==1:
            force = ref["force"]
    return moments,np.array(obs),force,float(weight@abs(field)**2)


def segment(optics,n,order):
    u,w = np.polynomial.legendre.leggauss(order)
    i = np.arange(n)
    c = (2*i+1)/n-1
    mean = response(optics,c[:,None]+u/n)@w/(2*n)
    return np.array([sum(mean),mean@(c+8e-6*np.exp(.5j*i)),
                     mean@(c*c+1/(3*n*n)-8e-6*np.exp(1j*i/3))])


def challenge(export):
    rng = np.random.default_rng(741129)
    steps = 2*np.exp(1j*np.deg2rad([-.32,90.64,179.27,271.12]))
    a,b = (.08,.025,-.09,.035,.018),(-.11,-.028,.093,-.047,-.023)
    for optics,gradient in ((a,.001),(b,.001),(b,0)):
        m,y,f,energy = continuous(optics,gradient,48)
        delta = max(abs(y-continuous(optics,gradient,32)[1]))
        for n in (64,256):
            pilot = segment(optics,n,16)
            diff = max(abs(pilot-segment(optics,n,8)))
            case,w = acquisition(rng,steps,pilot,y,gradient,2e-6,10**11)
            del case["modulus_cap"]
            case["shared_axes"] = True
            case["masks"] = dict(edges=np.linspace(-1,1,n+1).tolist(),error=[1e-5]*2)
            power = dict(count=int(rng.poisson(1e12*(1+8e-6)*energy+80)),
                         dark=int(rng.poisson(800)),duration_ratio=10,
                         scale=[1e12*(1-1e-5),1e12*(1+1e-5)],matched=True,
                         unsaturated=True,poisson=True,stable_dark=True)
            if export:
                print(json.dumps(dict(case,power=power),indent=2))
                return
            out = solve(**case,power=power)
            lo,hi = out["power"]["energy"]
            control = solve(**dict(case,modulus_cap=float(np.sqrt(hi)),alpha=case["alpha"]*24/26))
            truth = m[1]/m[0],m[2]/m[0],w@y/m[0]/sum(abs(w))
            for label,result in (("energy",out),("cap",control)):
                errors = [float(abs(v-complex(*result[k]["center"]))/result[k]["radius"])
                          for k,v in zip(("first","second","projection"),truth)]
                bounds = result.get("receiver",{}).get("conditional_N")
                accepted = bounds and (bounds[1]<-1e-28 if gradient else bounds[0]<=f<=bounds[1])
                print(label,optics[0],gradient,n,delta,diff,errors,lo<=energy<=hi,
                      result["masks"]["discretization"][0],bounds,
                      "pass",bool(accepted and max(errors)<=1 and lo<=energy<=hi
                                  and diff<1e-10 and delta<1e-9))


if __name__=="__main__":
    challenge("--export" in sys.argv)
