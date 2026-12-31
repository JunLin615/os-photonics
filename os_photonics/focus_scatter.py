"""Angular spectrum and radiatively corrected cubic dipoles for focus_loss."""
from math import pi

from .focus_loss import _channel, _epsilon


def _terms(np,pupil,a,b):
    modes = []
    if "modes" in pupil:
        for term in pupil["modes"]:
            order = term.get("order",0)
            exponent = term.get("exponent",0)
            x,y,z = term.get("offset_nm",[0,0,0])
            re,im = term["amplitude"]
            ax,ay = (complex(*z) for z in term["jones"]) if "jones" in term else (a,b)
            if (set(term)-{"order","exponent","offset_nm","amplitude","jones"}
                    or not abs(abs(ax)**2+abs(ay)**2-1)<1e-10
                    or not isinstance(order,int) or not np.isfinite([x,y,z,re,im,exponent]).all()
                    or exponent<0):
                raise ValueError("supply finite pupil terms with integer order and nonnegative exponent")
            modes.append((order,exponent,x,y,z,complex(re,im),ax,ay))
        if not modes:
            raise ValueError("supply nonempty modes")
    return modes


def _cluster(np,cells,pitch,k,host):
    """Homogeneous dipoles, coordinates scaled by vacuum k0, before interface return."""
    xyz = np.asarray([c["center_nm"] for c in cells],float)
    if cells and (xyz.shape!=(len(cells),3) or not np.isfinite(xyz).all()
            or np.min(xyz[:,2])<pitch/2
            or any(set(c)!={"center_nm","n"} for c in cells)):
        raise ValueError("supply cell n and center_nm xyz entirely in front")
    eps = np.array([_epsilon(c["n"]) for c in cells])
    if np.any(eps==host**2):
        raise ValueError("omit host-matched sites")
    # Moment in integrated contrast times the chosen E units.
    inv = (eps+2*host**2)/(3*host**2*(pitch*k)**3*(eps-host**2))
    bare = np.diag(np.repeat(inv-1j*host/(6*pi),3))
    for i,x in enumerate(xyz):
        for j,y in enumerate(xyz[:i]):
            if max(abs(x-y))<pitch*(1-1e-12):
                raise ValueError("overlapping cubes")
            r = k*np.linalg.norm(x-y)
            t = host*r
            u = k*(x-y)/r
            h = (1j*t-1)/t**2
            g = np.exp(1j*t)/(4*pi*r)*((1+h)*np.eye(3)-(1+3*h)*np.outer(u,u))
            bare[3*i:3*i+3,3*j:3*j+3] = bare[3*j:3*j+3,3*i:3*i+3] = -g

    return xyz,inv,bare


def coupled(np, layers, depths, probes, k, rear, host, pupil, a, b, cells, pitch, edges, receivers):
    if cells is None and pitch is None:
        cells,pitch = [],1
    elif not cells or not pitch or not 0 < pitch < float("inf"):
        raise ValueError("supply nonempty cells and positive pitch_nm")
    if cells and not any(et.imag or ez.imag for et,ez,d in layers) and any(
            max(et.real,ez.real)>max(host,rear)**2 for et,ez,d in layers):
        raise ValueError("possible transparent guided poles, use array_patch")
    xyz,inv,bare = _cluster(np,cells,pitch,k,host)
    inner,na = pupil.get("inner_na",0),pupil["na"]
    x0,y0 = pupil.get("origin_xy_nm",[0,0])
    omega = 2*pi*(np.sqrt(1-(inner/rear)**2)-np.sqrt(1-(na/rear)**2))
    modes = _terms(np,pupil,a,b)
    detectors = []
    if receivers is not None:
        if not receivers:
            raise ValueError("supply nonempty receivers")
        for r in receivers:
            side = r["side"]
            low,high = r.get("inner_na",0),r["na"]
            index = rear if side=="rear" else host
            jx,jy = (complex(*z) for z in r["jones"])
            if (set(r)-{"side","na","inner_na","jones","modes"}
                    or side not in ("rear","front") or not 0<=low<high<=index
                    or not abs(abs(jx)**2+abs(jy)**2-1)<1e-10):
                raise ValueError("expected receiver side, accessible NA and unit Jones pair")
            terms = _terms(np,r,jx,jy) or [(0,0,0,0,0,1,jx,jy)]
            detectors.append((side,low,high,terms))
    if edges is not None and (len(edges)<2 or edges[0]!=0 or edges[-1]!=max(host,rear)
                              or not all(x<y for x,y in zip(edges,edges[1:]))):
        raise ValueError("na_edges must increase from zero to the larger exterior index")
    cuts = sorted({0,inner,na,host,rear,*(x for _,l,h,_ in detectors for x in (l,h)),*(edges if edges is not None else [])})
    # Align forward and reverse samples including both exterior faces.
    samples = [[0,*xs,d] for xs,(_,_,d) in zip(depths,layers)]
    reverse = [[d-x for x in xs] for xs,(_,_,d) in zip(samples,layers)][::-1]

    def integrate(n,count,shift):
        nodes,g = np.polynomial.legendre.leggauss(n)
        t = (nodes+1)*pi/4
        s,ds = np.sin(t)**2,np.sin(2*t)*g*pi/4
        rings = [(x+(y-x)*s,(y-x)*ds) for x,y in zip(cuts,cuts[1:])]
        if cells:
            scale = np.log1p(26/(k*xyz[:,2].min()*cuts[-1]))
            tail = cuts[-1]*np.exp(scale*s)
            rings.append((tail,tail*scale*ds))
        q,dq = (np.concatenate(c) for c in zip(*rings))
        v,w = (np.sqrt(m*m-q*q+0j) for m in (rear,host))
        weight = q*dq/(2*pi*count)
        phi = 2*pi*(np.arange(count)+shift)/count
        C,S = np.cos(phi),np.sin(phi)
        X,Y = q[:,None]*C,q[:,None]*S
        def pupil_field(low,high,longitudinal,direction,terms):
            seen = (q>low)&(q<high)
            ax,ay = np.zeros_like(X,complex),np.zeros_like(X,complex)
            for m,e,x,y,z,c,jx,jy in terms:
                phase = m*phi-k*(X[seen]*x+Y[seen]*y+direction*longitudinal[seen,None].real*z)
                wave = c*(q[seen,None]/high)**e*np.exp(1j*phase)/longitudinal[seen,None]
                ax[seen] += jx*wave
                ay[seen] += jy*wave
            norm = float((weight*longitudinal.real)@np.sum(abs(ax)**2+abs(ay)**2,axis=1))
            if not 0 < norm < float("inf"):
                raise ValueError("vanishing or unresolved coherent pupil")
            return ax/np.sqrt(norm),ay/np.sqrt(norm),norm

        if modes:
            ax,ay,norm = pupil_field(inner,na,v,1,modes)
            norm *= (2*pi)**2/(rear*omega)
            phase = np.exp(-1j*k*(X*x0+Y*y0))
            ax *= phase
            ay *= phase
        else:
            illum = np.where((q>inner)&(q<na),2*pi/(v*np.sqrt(rear*omega)),0)
            amp = illum[:,None]*np.exp(-1j*k*(X*x0+Y*y0))
            ax,ay,norm = amp*a,amp*b,1.
        overlaps = np.zeros((len(detectors),2),complex)
        filters = []
        for side,low,high,terms in detectors:
            rearward = side=="rear"
            longitudinal,sign = (v,-1) if rearward else (w,1)
            dx,dy,_ = pupil_field(low,high,longitudinal,sign,terms)
            measure = (weight*longitudinal.real)[:,None]
            filters.append((side, (measure*(dy*C-dx*S).conj(),sign*measure*(dx*C+dy*S).conj())))
        rhs = np.zeros(len(bare),complex)
        matrix = bare.copy()
        traces = []
        channels = []
        def collect(background,radiated,z,side):
            for i,(face,kernel) in enumerate(filters):
                if face==side:
                    overlaps[i,0] += np.sum(kernel[tm]*background)
                    overlaps[i,1] += np.sum(kernel[tm]*radiated)
            factor = weight*z.real
            total = factor*np.sum(abs(background+radiated)**2,axis=1)
            if edges is not None:
                empty = factor*np.sum(abs(background)**2,axis=1)
                scatter = factor*np.sum(abs(radiated)**2,axis=1)
                cross = 2*factor*np.sum((background.conj()*radiated).real,axis=1)
                channels.append([[r[(q>lo)&(q<hi)].sum() for r in (empty,scatter,cross,total)]
                                 for lo,hi in zip(edges,edges[1:])])
            return total.sum()
        R,T = 0.,0.
        for tm in (False,True):
            rs,ts,up = _channel(np,layers,samples,q,w,v,k,rear,host,tm)
            rf,tf,down = _channel(np,layers[::-1],reverse,q,v,w,k,host,rear,tm)
            # TM amplitudes use magnetic sign for both directions.
            inc = (ax*C+ay*S) if tm else (ay*C-ax*S)
            transverse = np.ones_like(X)
            plus = np.stack([w[:,None]*C,w[:,None]*S,-q[:,None]*transverse],axis=2)/host if tm else (
                np.stack([-S*transverse,C*transverse,0*transverse],axis=2))
            minus = plus.copy()
            if tm:
                minus[:,:,:2] *= -1
            # Each row maps all source moments to one downward plane wave.
            emit = np.empty((*X.shape,len(rhs)),complex)
            for i,(x,y,z) in enumerate(xyz):
                phase = np.exp(1j*k*(w[:,None]*z-X*x-Y*y))
                emit[:,:,3*i:3*i+3] = minus*(phase*.5j/w[:,None])[:,:,None]
            for i,(x,y,z) in enumerate(xyz):
                phase = np.exp(1j*k*(w[:,None]*z+X*x+Y*y))
                project = (plus*(phase*weight[:,None])[:,:,None]).reshape(-1,3).T
                part = slice(3*i,3*i+3)
                rhs[part] += project@(ts[:,None]*inc).ravel()
                matrix[part] -= (project*rf.repeat(count))@emit.reshape(-1,len(rhs))
            traces.append((inc,rs,ts,up,rf,tf,down,emit))
        moment = np.linalg.solve(matrix,rhs)
        heat = -inv.imag*np.sum(abs(moment.reshape(-1,3))**2,axis=1)
        layers_A = np.zeros(len(layers))
        fields = [None]*sum(map(len,probes))
        for tm,(inc,rs,ts,up,rf,tf,down,emit) in enumerate(traces):
            scattered = emit@moment
            direct = np.zeros_like(inc)
            for i,(x,y,z) in enumerate(xyz):
                # Only propagating waves contribute to the upper far field.
                p = moment[3*i:3*i+3]
                proj = (w.real[:,None]*(C*p[0]+S*p[1])-q[:,None]*p[2])/host if tm else S*(-p[0])+C*p[1]
                direct += .5j*proj/w[:,None]*np.exp(-1j*k*(X*x+Y*y+w.real[:,None]*z))
            R += collect(rs[:,None]*inc,tf[:,None]*scattered,v,"rear")
            T += collect(ts[:,None]*inc,rf[:,None]*scattered+direct,w,"front")
            start,end = 0,len(down)
            for j,points in enumerate(probes):
                size = len(points)+2
                end -= size+1
                for l in range(size):
                    U,J = up[start+l]
                    D,L = down[end+l]
                    U = U[:,None]*inc+D[:,None]*scattered
                    J = J[:,None]*inc-L[:,None]*scattered
                    if l==0 or l==size-1:
                        flux = weight@np.sum((U*J.conj()).real,axis=1)
                        layers_A[j] += flux if l else -flux
                    else:
                        idx,x,y = points[l-1]
                        ph = weight[:,None]*np.exp(1j*k*(X*(x+x0)+Y*(y+y0)))
                        f = [J*C,J*S,-q[:,None]*U/layers[j][1],-U*S,U*C,0] if tm else [
                            -U*S,U*C,0,-J*C,-J*S,q[:,None]*U]
                        row = np.array([np.sum(ph*r) for r in f])*2*pi/rear
                        fields[idx] = (j,row+fields[idx][1] if tm else row)
                start += size+1
        return np.array([R,T,*layers_A,*heat]),fields,norm,np.array(channels),overlaps

    return integrate
