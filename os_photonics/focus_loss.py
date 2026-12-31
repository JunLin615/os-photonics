"""Focused rear illumination of passive uniaxial stacks, exp(-iwt)."""
import json
import sys
from math import isfinite, pi
from .focus_feedback import steady, deform, transient


def _epsilon(n):
    z = complex(*n) if isinstance(n,list) and len(n)==2 else complex(n)
    if not (z.real>0 and z.imag>=0 and isfinite(abs(z))):
        raise ValueError("expected passive [n,k] or positive real index")
    return z*z


def _channel(np, layers, depths, q, w, v, k, rear, host, tm):
    # Propagate the outgoing front state toward -z. U is E_s or Z0 H_p,
    # J is -Z0 H_radial or E_radial. Remove the growing exponential.
    U, J = np.ones_like(w), w/(host**2 if tm else 1)
    states = []
    log_gain = 0
    for (et,ez,d), points in zip(layers,depths):
        y = et if tm else 1
        z2 = et*(1-q*q/ez) if tm else et-q*q
        z = np.sqrt(z2)
        for x in [*points,d]:
            phase = k*x*z
            f = np.exp(-1j*phase.real)
            g = np.expm1(2j*phase)
            c = f*(1+g/2)
            b = np.divide(-f*g/2,z,out=np.full_like(z,-1j*k*x),where=z!=0)
            states.append((c*U+b*y*J,c*J+b*(z2/y)*U,log_gain+phase.imag))
        U,J,log_gain = states[-1]
    Y = v/(rear**2 if tm else 1)
    inc = rear if tm else 1
    drive = 2*inc*Y/(Y*U+J)
    reflection = (Y*U-J)/(Y*U+J)
    transmission = drive*np.exp(-log_gain)
    fields = []
    for a,b,h in states:
        gain = drive*np.exp(h-log_gain)
        fields.append((gain*a,gain*b))
    return reflection, transmission/(host if tm else 1), fields


def solve(*,source,wavelength_nm,support_layers,glass_pupil,rear_n,jones,
          near_nm=(),host_n=1,tolerance=1e-6,cells=None,pitch_nm=None,na_edges=None,receivers=None):
    """Solve a support, ordered from the front face toward the objective."""
    try:
        import numpy as np
    except ImportError:
        return dict(status="missing_dependency",requires=["numpy"])
    p = glass_pupil
    power,na,inner = p["power_W"],p["na"],p.get("inner_na",0)
    radial,azimuth = p.get("radial",10),p.get("azimuth",16)
    x0,y0 = p.get("origin_xy_nm",[0,0])
    if (set(p)-{"power_W","na","inner_na","radial","azimuth","origin_xy_nm","source","modes"}
            or not isinstance(source,str) or not source.strip() or not support_layers
            or not all(isfinite(x) for x in (wavelength_nm,power,host_n,rear_n,tolerance,x0,y0))
            or min(wavelength_nm,power,host_n,tolerance)<=0 or not 0<=inner<na<=rear_n
            or not isinstance(radial,int) or not 4<=radial<=128
            or not isinstance(azimuth,int) or not 6<=azimuth<=512):
        raise ValueError("supply a sourced stack and uniform rear annulus with valid sampling")
    a,b = (complex(*z) for z in jones)
    if not abs(abs(a)**2+abs(b)**2-1)<1e-10:
        raise ValueError("supply a unit Jones pair")
    layers = []
    for layer in support_layers:
        d = layer["thickness_nm"]
        if set(layer)-{"thickness_nm","n","n_z"} or not (isfinite(d) and d>0):
            raise ValueError("expected n, optional n_z and positive thickness_nm")
        layers.append((_epsilon(layer["n"]),_epsilon(layer.get("n_z",layer["n"])),d))
    edges = np.cumsum([0]+[d for _,_,d in layers])
    depths = [[] for _ in layers]
    probes = [[] for _ in layers]
    for i,(x,y,z) in enumerate(near_nm):
        if not all(map(isfinite,(x,y,z))) or not 0<=-z<=edges[-1]:
            raise ValueError("probe outside stack")
        j = min(len(layers)-1,int(np.searchsorted(edges,-z,side="right"))-1)
        depths[j].append(-z-edges[j])
        probes[j].append((i,x-x0,y-y0))

    k = 2*pi/wavelength_nm
    reference = power/(wavelength_nm*1e-9/rear_n)**2
    mu = lambda n: (max(0,(rear_n-n)*(rear_n+n)))**.5/rear_n
    lo,hi,critical = mu(na),mu(inner),mu(host_n)
    if hi<=lo:
        raise ValueError("unresolved angular width")
    omega = 2*pi*(hi-lo)

    def integrate(n,count,shift):
        # Gauss in sqrt(|cos(theta)-critical|) on each side of the light line.
        nodes,weights = np.polynomial.legendre.leggauss(n)
        rings = []
        for sign in (-1,1):
            l,h = sorted(max(0,sign*(u-critical))**.5 for u in (lo,hi))
            if h>l:
                t = l+(h-l)*(nodes+1)/2
                rings.append((critical+sign*t*t,weights*t*(h-l)))
        u,weights = (np.concatenate(col) for col in zip(*rings))
        v = rear_n*u
        q = rear_n*np.sqrt((1-u)*(1+u))
        w = np.sqrt(host_n**2-q*q+0j)
        args = np,layers,depths,q,w,v,k,rear_n,host_n
        rs,ts,s = _channel(*args,False)
        rp,tp,p = _channel(*args,True)
        # Uniform azimuth integrates each unit Jones projection to one half.
        mean = lambda f: float(weights@f/(2*(hi-lo)))
        R = mean(abs(rs)**2+abs(rp)**2)
        T = mean(w.real*(abs(ts)**2+abs(tp)**2)/v)
        phi = 2*pi*(np.arange(count)+shift)/count
        C,S = np.cos(phi),np.sin(phi)
        se,pe = b*C-a*S,a*C+b*S
        fields = [None]*len(near_nm)
        flux = [T]
        index = 0
        for j,points in enumerate(probes):
            for i,x,y in points:
                E,H = s[index]
                B,D = p[index]
                index += 1
                phase = np.exp(1j*k*q[:,None]*(x*C+y*S))
                phase *= weights[:,None]*(2*pi/count)/np.sqrt(omega*rear_n)
                def mix(f,g):
                    return f@(phase@g)
                fields[i] = (j,np.array([
                    mix(D,pe*C)-mix(E,se*S),mix(D,pe*S)+mix(E,se*C),mix(-q*B/layers[j][1],pe),
                    -mix(H,se*C)-mix(B,pe*S),-mix(H,se*S)+mix(B,pe*C),mix(q*E,se)]))
            E,H = s[index]
            B,D = p[index]
            index += 1
            flux.append(mean((E*H.conj()+D*B.conj()).real/v))
        return np.array([R,T,*np.diff(flux)]),fields,1.,np.array([]),np.array([])

    if cells is not None or pitch_nm is not None or "modes" in p or na_edges is not None or receivers is not None:
        from .focus_scatter import coupled
        integrate = coupled(np,layers,depths,probes,k,rear_n,host_n,p,a,b,cells,pitch_nm,na_edges,receivers)
    budget,fields,norm,channels,overlaps = integrate(2*radial,2*azimuth,.5)
    def delta(other):
        values,rows,other_norm,ports,amplitudes = other
        return max([float(np.max(abs(overlaps-amplitudes),initial=0)),abs(other_norm/norm-1),float(np.max(abs(ports-channels),initial=0)),float(np.max(abs(values-budget)))]+[
            float(np.linalg.norm(row-ref)) for (_,row),(_,ref) in zip(rows,fields)])
    dr = delta(integrate(radial,2*azimuth,.5))
    da = delta(integrate(2*radial,azimuth,.125))
    rows = []
    pairs = lambda f: [[float(z.real),float(z.imag)] for z in f]
    for point,(j,f) in zip(near_nm,fields):
        E,H = f[:3],f[3:]
        et,ez,_ = layers[j]
        loss = et.imag*sum(abs(E[:2])**2)+ez.imag*abs(E[2])**2
        rows.append(dict(point_nm=point,support_layer=j,E=pairs(E),Z0H=pairs(H),
                         poynting_W_m2=(reference*np.cross(E,H.conj()).real).tolist(),
                         density_W_m3=float(reference*k*1e9*loss)))
    residual = float(1-sum(budget))
    result = dict(status="computed" if max(dr,da,abs(residual))<=tolerance else "quadrature_unresolved",
                  source=source,incident_W=power,reference_W_m2=reference,
                  wavelength_nm=wavelength_nm,reflected_W=float(power*budget[0]),
                  transmitted_W=float(power*budget[1]),absorbed_W=(power*budget[2:2+len(layers)]).tolist(),
                  balance_error_W=power*residual,radial_change=dr,azimuth_change=da,
                  tolerance=tolerance,rows=rows)
    if cells is not None:
        result["cell_absorbed_W"] = (power*budget[2+len(layers):]).tolist()
    if "modes" in p:
        result["pupil_mean_square"] = norm
    if na_edges is not None:
        keys = ("empty_W","scattered_W","interference_W","total_W")
        result["annuli"] = [
            dict(na=[lo,hi],side=side,polarization=pol,**dict(zip(keys,(power*row).tolist())))
            for (pol,side),channel in zip((("s","rear"),("s","front"),("p","rear"),("p","front")),channels)
            for lo,hi,row in zip(na_edges,na_edges[1:],channel)]
    if receivers is not None:
        result["receivers"] = []
        for spec,(empty,scatter) in zip(receivers,overlaps):
            e,s,t = pairs(power**.5*np.array([empty,scatter,empty+scatter]))
            result["receivers"].append(dict(mode=spec,empty_sqrt_W=e,scattered_sqrt_W=s,
                                            total_sqrt_W=t,total_W=float(power*abs(empty+scatter)**2)))
    json.dumps(result,allow_nan=False)
    return result


if __name__=="__main__":
    payload = json.load(sys.stdin)
    run = transient if "times_s" in payload else steady if "case" in payload else solve
    json.dump(run(**payload),sys.stdout,allow_nan=False)
