"""Transfer polarized optical quadrature rings to Cartesian thermal cells."""
import json
import math
import sys


def finite(v):
    return type(v) in (float,int) and math.isfinite(v)


def triple(v):
    return isinstance(v,(list,tuple)) and len(v)==3 and all(map(finite,v))


def map_rings(*,source,rings,center_m,axes_bench,grid,absorbed_W):
    """Each ring carries integrated watts with optional second harmonic modulation."""
    if (not isinstance(source,str) or not source.strip() or not triple(center_m)
            or not finite(absorbed_W) or absorbed_W<0
            or not isinstance(rings,list) or not 1<=len(rings)<=8192):
        raise ValueError("require sourced rings, center and reference absorption")
    if (not isinstance(axes_bench,(list,tuple)) or len(axes_bench)!=3 or
            not all(map(triple,axes_bench))):
        raise ValueError("supply three local axes in bench coordinates")
    x,y,z = axes_bench
    if (any(abs(math.hypot(*v)-1)>1e-12 for v in axes_bench) or
            abs(math.fsum(a*b for a,b in zip(x,y)))>1e-12 or
            any(abs(z[i]-x[j]*y[k]+x[k]*y[j])>1e-12 for i,j,k in
                ((0,1,2),(1,2,0),(2,0,1)))):
        raise ValueError("expected right-handed orthonormal axes")
    shape,origin,step = (grid[k] for k in ("shape","origin_m","spacing_m"))
    if (grid.get("frame")!="bench" or not all(map(triple,[shape,origin,step])) or
            any(type(n)!=int or n<=0 for n in shape) or math.prod(shape)>1000000 or
            min(step)<=0 or not 0<math.prod(step)<math.inf or len(rings)*sum(shape)>2000000):
        raise ValueError("invalid bench grid or excessive ring-plane budget")
    watts = [0.]*math.prod(shape)
    moments = [0.,0.,0.]
    mapped = [0.,0.,0.]
    losses = []
    total = 0.
    for number,ring in enumerate(rings):
        rho,height,p = (ring[k] for k in ("rho_nm","z_nm","watts"))
        if not all(map(finite,[rho,height,p])) or min(rho,p)<0:
            raise ValueError("expected finite ring with nonnegative radius and watts")
        beta = ring.get("cos2",0.)
        gamma = ring.get("sin2",0.)
        if not finite(beta) or not finite(gamma) or math.hypot(beta,gamma)>1+1e-14:
            raise ValueError("require nonnegative angular density with second harmonic norm <= 1")
        total += p
        # Work relative to the lower corner, in receiver-cell units.
        c = [(center_m[i]-origin[i]+height*1e-9*z[i])/step[i] for i in range(3)]
        a = [rho*1e-9*x[i]/step[i] for i in range(3)]
        b = [rho*1e-9*y[i]/step[i] for i in range(3)]
        events = {0.,math.tau}
        for i,n in enumerate(shape):
            moments[i] += p*c[i]
            amp = math.hypot(a[i],b[i])
            if not amp:
                continue
            phase = math.atan2(b[i],a[i])
            for edge in range(n+1):
                ratio = (edge-c[i])/amp
                if -1<=ratio<=1:
                    angle = math.acos(ratio)
                    events.update(((phase-angle)%math.tau,(phase+angle)%math.tau))
        angles = sorted(events)
        lost = 0.
        for left,right in zip(angles,angles[1:]):
            mid = (left+right)/2
            u,v = math.cos(mid),math.sin(mid)
            point = [c[i]+a[i]*u+b[i]*v for i in range(3)]
            span = right-left
            contrast = beta*math.cos(2*mid)+gamma*math.sin(2*mid)
            fraction = max(0.,span+contrast*math.sin(span))/math.tau
            if any(not 0<=q<=n for q,n in zip(point,shape)):
                lost += fraction
                continue
            ix,iy,iz = indices = [min(n-1,int(q)) for q,n in zip(point,shape)]
            watts[ix+shape[0]*(iy+shape[1]*iz)] += p*fraction
            for i,index in enumerate(indices):
                mapped[i] += p*fraction*(index+.5)
        if lost:
            losses.append(dict(index=number,fraction=lost,watts=p*lost))
    received = math.fsum(watts)
    lost = math.fsum(item["watts"] for item in losses)
    def centroid(values,p):
        return [o+s*(v/p) for o,s,v in zip(origin,step,values)] if p else None
    result = None
    if not losses:
        result = dict(frame="bench",shape=shape,origin_m=origin,spacing_m=step,
                      generation_W_m3=[w/math.prod(step) for w in watts])
    return dict(source=source,status="incomplete" if losses else "mapped",grid=result,
                total_W=total,absorbed_W=absorbed_W,optical_error_W=total-absorbed_W,
                mapped_W=received,unmapped_W=lost,balance_error_W=total-received-lost,
                centroid_m=centroid(moments,total),mapped_centroid_m=centroid(mapped,received),
                uncovered=losses)


if __name__=="__main__":
    print(json.dumps(map_rings(**json.load(sys.stdin)),allow_nan=False))
