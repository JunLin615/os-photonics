"""Arb enclosures for the synthetic low-edge shutter, #7 comment 8228879216."""
from fractions import Fraction as F
from flint import arb as B, arb_series as S, ctx
import numpy as np

from pupil_gauge_spline import request, columns, scatter, solve


def ball(x):
    return B(str(x))


def transfer(wl,u,v):
    # Constant indices, eight identical periods. Off-diagonal entries
    # have their factor of i removed. det=1 so M²=tr(M) M−I.
    h = u*u+v*v
    def medium(n):
        n = B(n)
        q = (n*n-h).sqrt()
        return q,(q,n*n/q)
    air = medium(1)[1]
    glass = medium("1.52")[1]
    def layer(n):
        q,y = medium(n)
        phase = B.pi()*250*q/((B(n)**2-B(".5")).sqrt()*wl)
        z,t = phase.sin_cos()
        return [(t,z/r,z*r,t) for r in y]
    out = []
    for l,r,y,g in zip(layer("2.15"),layer("1.45"),air,glass):
        a,b,c,d = l
        i,j,k,m = r
        a,b,c,d = a*i-b*k,a*j+b*m,c*i+d*k,d*m-c*j
        for _ in range(3):
            tr = a+d
            a,b,c,d = a*tr-1,b*tr,c*tr,d*tr-1
        e,f = y*a+g*d,c+y*g*b
        out.append(4*y*g/(e*e+f*f))
    s,p = out
    delta = (p-s)*u*u/h
    return s+delta,p-delta,p


def angular(center,radius):
    # Three-node Gauss on each open rectangle. The normalized 1D
    # remainder for a sixth Taylor coefficient has factor 4/175.
    node = (B(3)/5).sqrt()
    nodes = [(-node,B(5)/18),(B(0),B(4)/9),(node,B(5)/18)]
    total = [S([0]) for _ in range(3)]
    wl = S([center,radius])
    band = center+B(0,radius)
    du,dv = B(".000475"),B(".001")
    for mid in (B(".734525"),B(".735525")):
        u,v = mid+B(0,du),B(0,dv)
        # Tensor error: integral of first remainder plus positive
        # quadrature of second remainder, both uniform on this box.
        left = transfer(band,S([u,du]),v)
        right = transfer(band,u,S([v,dv]))
        spectral = transfer(S([band,radius]),u,v)
        for j in range(3):
            error = ((left[j][6].abs_upper()+right[j][6].abs_upper())*4/175
                     +spectral[j][6].abs_upper())
            total[j] += B(0,error)/2
        for x,a in nodes:
            for y,b in nodes:
                for j,t in enumerate(transfer(wl,mid+x*du,y*dv)):
                    total[j] += S([t[k] for k in range(6)])*(a*b/2)
    return [(value-B(".04"))*B(".95") for value in total]


def interpolate(grid,values,x):
    for a,b,y,z in zip(grid,grid[1:],values,values[1:]):
        if a<=x<=b:
            return y+(x-a)*(z-y)/(b-a)
    raise ValueError("outside interpolation grid")


def linear(grid,values,l,h):
    a,b = [ball(interpolate(grid,values,x)) for x in (l,h)]
    return S([(a+b)/2,(b-a)/2])


def mean(poly):
    # Coefficient radii include a pointwise Taylor remainder that can
    # vary with wavelength. Only the midpoints of odd terms cancel.
    return sum((B(0,poly[i].rad()) if i%2 else poly[i])/(i+1) for i in range(9))


def bound(poly):
    # Triangle bound on the mean absolute residual on [-1,1].
    return sum(poly[i].abs_upper()/(i+1) for i in range(9))


def enclose(point,grid,studies,n):
    knots = [F(-1),F(-1,3),F(1,3),F(1)]
    powers = [[q*m for q,m in zip(point[i:8:2],[3,F(3,2),F(3,2),3])] for i in range(2)]
    edges = sorted(set(knots+[F(2*j,n)-1 for j in range(n+1)]))
    nominal = ball(point[-1])*angular(B(690),B(0))[2][0]
    shift,bounds = [B(0) for _ in studies],[B(0) for _ in studies]
    for l,h in zip(edges,edges[1:]):
        center,radius = ball((l+h)/2),ball((h-l)/2)
        x = S([center,radius])
        responses = angular(532+24*center,24*radius)
        density = [linear(knots,row,l,h) for row in powers]
        weighted = sum(a*b for a,b in zip(density,responses))
        nominal += mean(weighted)*(2*radius)
        # Split at modulation knots without changing the wavelength
        # model used for the nominal and unrestricted dual integrals.
        parts = [l]+[a for a in grid if l<a<h]+[h]
        for start,end in zip(parts,parts[1:]):
            local = S([ball((start+end-l-h)/(h-l)),ball((end-start)/(h-l))])
            segment = S([0])
            for i in reversed(range(7)):
                segment = segment*local+weighted[i]
            for j,(modulation,_) in enumerate(studies):
                shift[j] += mean(segment*linear(grid,modulation,start,end))*ball(end-start)
        for j,(_,dual) in enumerate(studies):
            residual = weighted
            for state,row in zip(density,dual):
                q = S([0])
                for a in reversed(row):
                    q = q*x+a
                residual -= state*q
            bounds[j] += bound(residual)*(2*radius)/20
    return nominal,[nominal-v for v in shift],[b.upper() for b in bounds]


def prepare():
    standards = [-1,1,.5,0,-.5,-.75]
    nodes = {F(j,96)-1 for j in range(193)}
    nodes.update(y for x in standards for d in (-1,1)
                 for y in [F(x)+F(d,9600)] if -1<y<1)
    grid = sorted(nodes)
    data,_,point,_,_,_ = request(exact=True)
    assert sum(point)==1 and min(point)>=0
    numeric = np.array(list(map(float,point)))
    weights,_ = columns(12,len(grid)-1,numeric,scatter,np.array(grid,dtype=float))
    studies = []
    for k in (2,3):
        result = solve(offsets_nm=[-24,-8,8,24],scale_nm=24,anchor_nm=532,compensation_nm=450,
                       slope=.012,curvature=-.025,powers_by_state=[list(map(str,point[i:8:2])) for i in (0,1)],
                       standards_x=standards,order=k,maximum=.05,response_W=weights.tolist(),
                       grid_x=list(map(str,grid)))
        dual = list(map(ball,result["multipliers"]))
        vector = list(map(F,result["modulation"]))
        assert max(map(abs,vector))<=F(1,20)
        assert all(vector[grid.index(s)]==0 for s in standards)
        studies.append((vector,[dual[:k+1],dual[k+1:]]))
    assert ctx.cap>=9
    # An odd coefficient with wavelength-dependent error can contribute
    # as much as the integral of |t|, even though a constant one cancels.
    assert mean(S([0,B(0,1)])).contains(B(".5"))
    return data,point,numeric,grid,studies,result["multipliers"]


def main():
    data,point,numeric,grid,studies,_ = prepare()
    for n in (96,192):
        nominal,low,bounds = enclose(point,grid,studies,n)
        print(n,nominal,low,bounds,flush=True)
        assert abs(nominal-ball(numeric@data["optics"]["response_W"]["low"]))<B("1e-9")
        assert nominal>0 and low[0]<0 and nominal>bounds[1] and low[1]>=nominal-bounds[1]


if __name__=="__main__":
    with ctx.workprec(112):
        main()
