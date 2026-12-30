"""Independent cell integration of fabricated coherent pilot masks."""
import sys
import json
from slit_centers import fields,np,solve,acquisition


def segmented(optics,n,order,paired=False):
    beta,t,q,r = optics
    bound = .94*(abs(beta)+(1+abs(beta))*(abs(t)+2*abs(q)+3*abs(r)))
    assert bound<=.6
    if paired:
        d = abs(t)+2*abs(q)+3*abs(r)
        assert .94*(2*abs(beta)*d+(1+abs(beta))*(2*abs(q)+6*abs(r)+d*d))<=.8
    i = np.arange(n)
    u,w = np.polynomial.legendre.leggauss(order)
    center = (2*i+1)/n-1
    x = center[:,None]+u/n
    response = .94*np.exp(.07j)*(1+beta*x)*np.exp(1j*x*(t+x*(q+r*x)))
    weight = response@w/(2*n)
    first = center.copy()
    second = center**2+1/(3*n*n)
    if paired:
        # Fit constant and linear response by direct polynomial integrals.
        for j in range(0,n,2):
            lo,hi = 2*j/n-1,2*(j+2)/n-1
            matrix = np.array([[1,1],center[j:j+2]])*2/n
            for k,settings in ((1,first),(2,second)):
                rhs = [(hi**p-lo**p)/p for p in (k+1,k+2)]
                settings[j:j+2] = np.linalg.solve(matrix,rhs)
        assert max(max(abs(first)),max(abs(second)))+1e-5<=1
    first = first+8e-6*np.exp(.5j*i)
    second = second-8e-6*np.exp(1j*i/3)
    return np.array([weight.sum(),weight@first,weight@second])


def challenge(export=False,pairs=False):
    rng = np.random.default_rng(741126 if pairs else 741122)
    steps = 2*np.exp(1j*np.deg2rad([-.32,90.64,179.27,271.12]))
    a,b = (.083,.024,-.10,.028),(-.12,-.026,.085,-.052)
    if pairs:
        a,b = (.085,.018,-.095,.031),(-.107,-.027,.098,-.041)
    for optics,gradient in ((a,.001),(b,.001),(b,0)):
        m,y,f = fields(optics,gradient,48,14)
        for n,paired in ([(16,False),(16,True)] if pairs else [(16,False),(64,False)]):
            pilot = segmented(optics,n,16,paired)
            delta = max(abs(pilot-segmented(optics,n,8,paired)))
            case,w = acquisition(rng,steps,pilot,y,gradient,2e-6,10**11)
            case["shared_axes"] = True
            case["receiver"]["study"]["source"] = "synthetic segmented masks, gradient %g"%gradient
            masks = dict(edges=np.linspace(-1,1,n+1).tolist(),error=[1e-5]*2)
            smooth = dict(masks,lipschitz=.6)
            layouts = [("smooth",smooth),("rough",masks),("invalid",None)]
            if pairs:
                layouts = [("paired",dict(masks,layout="paired",curvature=.8))] if paired else layouts[:1]
            if export and (not pairs or paired):
                print(json.dumps(dict(case,masks=layouts[0][1]),indent=2))
                return
            truths = m[1]/m[0],m[2]/m[0],w@y/m[0]/sum(abs(w))
            if export:
                continue
            for label,mask in layouts:
                result = solve(**case,masks=mask)
                errors = [float(abs(v-complex(*result[k]["center"]))/result[k]["radius"])
                          for k,v in zip(("first","second","projection"),truths)]
                bounds = result.get("receiver",{}).get("conditional_N")
                accepted = bounds and (bounds[1]<-1e-28 if gradient else bounds[0]<=f<=bounds[1])
                if pairs:
                    width = result["masks"]["discretization"][0]
                    if paired:
                        print("reduction",baseline/width,"passes",baseline>=5*width)
                    else:
                        baseline = width
                print(label,optics[0],gradient,n,delta,errors,bounds,
                      "meets",bool(accepted and max(errors)<=1 and delta<1e-10))


if __name__=="__main__":
    challenge("--export" in sys.argv,"--pairs" in sys.argv)
