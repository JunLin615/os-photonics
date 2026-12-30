"""Front strip averages above a periodic, piecewise constant volume source."""
from math import cos, exp, expm1, fsum, isfinite, pi, sin


def surface(heat, *, k_W_mK, bath_K, probes, harmonics=128):
    """Insulated front, periodic sides, isothermal rear, uniform conduction.

    Average over equal contiguous x strips from the low-x edge of one
    period. Bound the Fourier tail for this fixed mapped source only.
    """
    grid = heat["grid"]
    if heat["status"]!="mapped" or not grid or grid["frame"]!="bench":
        raise ValueError("expected mapped bench heat")
    nx,ny,nz = grid["shape"]
    dx,length,dz = grid["spacing_m"]
    q = grid["generation_W_m3"]
    if not (ny==1 and len(q)==nx*nz and
            all(type(v)==int and v>0 for v in (nx,nz,probes,harmonics)) and
            all(isfinite(x) and x>0 for x in (dx,length,dz,k_W_mK,bath_K)) and
            all(isfinite(v) and v>=0 for v in q) and
            harmonics*(nx*nz+probes)<=4000000):
        raise ValueError("expected finite periodic strip and bounded mode count")
    L,H = dx*nx,dz*nz
    means = [fsum(q[j*nx:j*nx+nx])/nx for j in range(nz)]
    watts = L*length*dz*fsum(means)
    if not abs(watts-heat["total_W"])<=1e-10*watts:
        raise ValueError("inconsistent mapped power")
    mean = fsum(v*dz*(H-(j+.5)*dz) for j,v in enumerate(means))/k_W_mK
    values = [0.]*probes
    for m in range(1,harmonics+1):
        if m%nx==0 or m%probes==0:
            continue
        k = 2*pi*m/L
        # Integrate sinh(k(H-z))/(k cosh(kH)) on each depth interval.
        base = -expm1(-k*dz)/((1+exp(-2*k*H))*k*k)
        w = [base*exp(-k*j*dz)*(-expm1(-k*(2*nz-2*j-1)*dz)) for j in range(nz)]
        g = [fsum(w[j]*q[j*nx+i] for j in range(nz)) for i in range(nx)]
        a = fsum(v*cos(2*pi*m*(i+.5)/nx) for i,v in enumerate(g))
        b = fsum(v*sin(2*pi*m*(i+.5)/nx) for i,v in enumerate(g))
        x,y = pi*m/nx,pi*m/probes
        factor = 2*(sin(x)/x)*(sin(y)/y)/(nx*k_W_mK)
        for i in range(probes):
            angle = 2*y*(i+.5)
            values[i] += factor*(a*cos(angle)+b*sin(angle))
    tail = (2*max(means)/k_W_mK)*(L/(2*pi))**2*nx*probes/(3*pi*pi*harmonics**3)
    if not all(map(isfinite,[tail,*values])):
        raise ValueError("unresolved temperature")
    return dict(_readings(heat,mean,values,bath_K),tail_K=tail,
                harmonics=harmonics,probe_width_m=L/probes,total_W=watts)


def optical_surface(result, *, k_W_mK, bath_K, probes):
    """Front strip averages using crystalheat's optical Green moments."""
    heat = result["volume"]
    grid = heat["grid"]
    if not (grid and heat["status"]=="mapped" and "harmonics" in result and
            type(probes)==int and 1<=probes<=4096 and
            all(isfinite(t) and t>0 for t in (k_W_mK,bath_K))):
        raise ValueError("expected surface kernel, mapped grid, probes and positive k, bath")
    nx,_,nz = grid["shape"]
    dx,length,dz = grid["spacing_m"]
    # Use the optical first moment, before receiver cell placement.
    back = grid["origin_m"][2]+nz*dz
    mean = 0.
    if heat["total_W"]:
        mean += (back-heat["centroid_z_m"])*heat["total_W"]/(nx*dx*length*k_W_mK)
    values = [0.]*probes
    for mode in result["harmonics"]:
        m = mode["m"]
        a,b = mode["coefficient_W_m"]
        if m%probes==0:
            continue
        h = pi*m/probes
        factor = sin(h)/(h*k_W_mK)
        for i in range(probes):
            phase = (2*i+1-probes)*h
            values[i] += factor*(a*cos(phase)-b*sin(phase))
    if not all(map(isfinite,values)):
        raise ValueError("unresolved surface harmonics")
    return dict(_readings(heat,mean,values,bath_K),
                probe_width_m=nx*dx/probes,total_W=heat["total_W"])


def _readings(heat,mean,contrast,bath):
    rise = [mean+v for v in contrast]
    absolute = [bath+v for v in rise]
    if not all(map(isfinite,absolute)):
        raise ValueError("unresolved surface temperature")
    return dict(source=heat["source"],temperature_K=absolute,mean_K=bath+mean,
                rise_K=rise,mean_rise_K=mean,modulation_K=contrast)
