"""Independent cell integration of fabricated coherent pilot masks."""
import sys
import json
from slit_centers import fields,np,solve,acquisition


def segmented(optics,n,order):
    beta,t,q,r = optics
    bound = .94*(abs(beta)+(1+abs(beta))*(abs(t)+2*abs(q)+3*abs(r)))
    assert bound<=.6
    i = np.arange(n)
    u,w = np.polynomial.legendre.leggauss(order)
    center = (2*i+1)/n-1
    x = center[:,None]+u/n
    response = .94*np.exp(.07j)*(1+beta*x)*np.exp(1j*x*(t+x*(q+r*x)))
    weight = response@w/(2*n)
    first = center+8e-6*np.exp(.5j*i)
    second = center**2+1/(3*n*n)-8e-6*np.exp(1j*i/3)
    return np.array([weight.sum(),weight@first,weight@second])


def challenge(export=False):
    rng = np.random.default_rng(741122)
    steps = 2*np.exp(1j*np.deg2rad([-.32,90.64,179.27,271.12]))
    a,b = (.083,.024,-.10,.028),(-.12,-.026,.085,-.052)
    for optics,gradient in ((a,.001),(b,.001),(b,0)):
        m,y,f = fields(optics,gradient,48,14)
        for n in (16,64):
            pilot = segmented(optics,n,16)
            delta = max(abs(pilot-segmented(optics,n,8)))
            case,w = acquisition(rng,steps,pilot,y,gradient,2e-6,10**11)
            case["shared_axes"] = True
            case["receiver"]["study"]["source"] = "synthetic segmented masks, gradient %g"%gradient
            masks = dict(edges=np.linspace(-1,1,n+1).tolist(),error=[1e-5]*2)
            if export:
                print(json.dumps(dict(case,masks=dict(masks,lipschitz=.6)),indent=2))
                return
            truths = m[1]/m[0],m[2]/m[0],w@y/m[0]/sum(abs(w))
            for label,mask in (("smooth",dict(masks,lipschitz=.6)),("rough",masks),("invalid",None)):
                result = solve(**case,masks=mask)
                errors = [float(abs(v-complex(*result[k]["center"]))/result[k]["radius"])
                          for k,v in zip(("first","second","projection"),truths)]
                bounds = result.get("receiver",{}).get("conditional_N")
                accepted = bounds and (bounds[1]<-1e-28 if gradient else bounds[0]<=f<=bounds[1])
                print(label,optics[0],gradient,n,delta,errors,bounds,
                      "meets",bool(accepted and max(errors)<=1 and delta<1e-10))


if __name__=="__main__":
    challenge("--export" in sys.argv)
