"""First transmitted path of a uniform synthetic D510 sheet. Vacuum nm."""
from cmath import exp as phase
from math import ceil, cos, erf, exp, pi, radians, sin, sqrt
from pathlib import Path
from runpy import run_path

gauss = run_path(str(Path(__file__).with_name("strip_y.py")))["gauss"]


def transmission(u,v,depth,pol,k,returns):
    """532 nm D510 center, air to coating to glass and once through rear."""
    def q(n):
        return sqrt(n*n-u*u-v*v)

    def y(n):
        return q(n) if pol=="s" else n*n/q(n)
    adm,reverse,t = y(1.),0.,1.
    for n in (2.15,1.45)*8+(1.52,):
        glass = n==1.52
        index = n if glass else n+.0018
        d = depth if glass else 510/4/sqrt(n*n-.5)
        nxt = y(index)
        r = (adm-nxt)/(adm+nxt)
        z = phase(1j*k*d*q(index))
        den = 1-r*reverse
        t *= z*sqrt(1-r*r)/den
        reverse = (reverse-r)*z*z/den
        adm = nxt
    rear = (adm-y(1.))/(adm+y(1.))
    if returns:
        t /= 1-reverse*rear
    return t*sqrt(1-rear*rear)


def window(*,waist,half_width,depth,pol,refinement=1,free=False,correction='none',pupil=1.,returns=False):
    """Unit power per x length. Sample in v=ky/k. Integrate over y."""
    u,limit = sin(radians(50)),cos(radians(50))
    k = 2*pi/532
    L = k*waist
    cap = min(limit,10/L,pupil)
    retained = erf(cap*L/sqrt(2))
    # v=cap sin(s) regularizes the air cutoff. Limit phase change
    # from glass propagation and y displacement per quadrature panel.
    slope = k*(depth*cap**2/sqrt(1.52**2-u**2-cap**2)+half_width*cap)
    if correction not in ("none","exact","quadratic"):
        raise ValueError("choose none, exact or quadratic correction")
    if correction=="exact":
        slope = k*half_width*cap
    if returns:
        # First-pass compensation does not cancel relative return phases.
        harmonics = 8 if pol=="p" else 22
        slope += harmonics*k*depth*cap**2/sqrt(1.52**2-u**2-cap**2)
    count = (10+ceil(pi/2*slope/6))*refinement
    nodes = list(gauss(0.,half_width,refinement))
    fields = [[0j]*4 for _ in nodes]
    total = 0.
    for angle,weight in gauss(0.,pi/2,count):
        v = cap*sin(angle)
        dv = weight*cap*cos(angle)
        w = sqrt(1-u*u-v*v)
        r = sqrt(u*u+v*v)
        A = sqrt(L/(sqrt(2*pi)*retained))*exp(-.25*(v*L)**2)
        if not free:
            A *= transmission(u,v,depth,pol,k,returns)
            b = sqrt(1.52**2-u*u)
            if correction=="exact":
                A *= phase(1j*k*depth*v*v/(b+sqrt(b*b-v*v)))
            elif correction=="quadratic":
                A *= phase(1j*k*depth*v*v/(2*b))
        total += 2*dv*abs(A)**2
        factor = dv*sqrt(k/(2*pi*w))*A
        # Pair ±v explicitly. p=(uw,vw,-r²)/r, s=(-v,u,0)/r.
        # E=p gives Z0 H=s. E=s gives Z0 H=-p.
        for (y,_),row in zip(nodes,fields):
            even = 2*factor*cos(k*y*v)/r
            odd = 2j*factor*sin(k*y*v)/r
            px,py,sx,sy = u*w*even,v*w*odd,-v*odd,u*even
            ex,ey,hx,hy = (px,py,sx,sy) if pol=="p" else (sx,sy,-px,-py)
            row[0] += ex
            row[1] += ey
            row[2] += hx
            row[3] += hy
    signed = sum(2*dy*(ex*hy.conjugate()-ey*hx.conjugate()).real
                 for (_,dy),(ex,ey,hx,hy) in zip(nodes,fields))
    return total,signed


if __name__=="__main__":
    for pol in ("p","s"):
        unit,cut = window(waist=10000,half_width=5000,depth=0,pol=pol,free=True)
        assert abs(unit-1)<1e-10 and abs(cut-erf(1/sqrt(2)))<2e-4
        q = dict(waist=500,half_width=1000,depth=500000,pol=pol)
        coarse = window(**q)
        fine = window(**q,refinement=2)
        assert 0<fine[1]<.05*fine[0] and fine[0]<1
        assert max(abs(a-b) for a,b in zip(coarse,fine))<1e-7
        print("Rear signed flux",pol,coarse,fine,cut)

        # Independent characteristic-matrix + signed uniform ky midpoint
        # quadrature (16384 angular samples, 64 spatial midpoints).
        reference = ((.074618545,.000636123,.043450748,.073600348) if pol=="p"
                     else (.001046741,.000013368,.000826814,.001046265))
        corrected = [window(**q,correction=name) for name in ("quadratic","exact")]
        assert all(abs(t-fine[0])<2e-8 for t,_ in corrected)
        compared = [*fine,corrected[0][1],corrected[1][1]]
        assert max(abs(x-y) for x,y in zip(reference,compared))<2e-6
        assert fine[1]<corrected[0][1]<corrected[1][1]
        print("Phase comparison",pol,compared)

        # Fresh input with a hard propagating pupil, normalized after cut.
        reference = ([(.068242659,.065733007),(.069020179,.066532311)] if pol=="p"
                     else [(.001153540,.001003002),(.001246832,.001085712)])
        for depth,expected in zip((500000,500100),reference):
            bounded = dict(q,depth=depth,pupil=.4,correction="exact")
            single = window(**bounded)
            multi = window(**bounded,returns=True)
            assert abs(multi[0]-expected[0])<1e-7 and abs(multi[1]-expected[1])<5e-7
            if depth==500000:
                control = single
                nominal = multi
            else:
                assert abs(control[1]-single[1])<1e-11
                assert abs(nominal[1]-multi[1])>5e-5
            print("Pupil returns",pol,depth,single,multi)
