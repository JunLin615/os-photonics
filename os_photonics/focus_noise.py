"""Covariance of finite gates from independent Poisson and white current sources."""
from cmath import exp
from math import pi, expm1, sin, fsum, isfinite


def _integral(z,width):
    # Endpoint-referenced exponential. Re(z) >= 0 even for long exposures.
    if not z:
        return width
    x = -z*width
    return -(expm1(x.real)+exp(x.real)*complex(-2*sin(x.imag/2)**2,sin(x.imag)))/z


def _kernels(rate,a,b,t,mixer):
    """Responses to a unit charge at t+u, u<=0 within the current segment."""
    start = max(t,a)
    tail = exp(-rate*(b-t))
    end = [(rate*tail,rate)]
    if t<=a:
        charge = [(-expm1(-rate*(b-a))*exp(-rate*(a-t)),rate)]
    else:
        charge = [(1.,0),(-tail,rate)]
    if mixer is None:
        return [end,charge]
    w = 2j*pi*mixer["reference_Hz"]
    scale = 2*rate/(rate-w)*exp(1j*mixer["phase_rad"])/(b-a)
    xy = [(scale*exp(w*start-rate*(start-t)),rate if t<=a else w),
          (-scale*tail*exp(w*b),rate)]
    x = [(c/2,z) for c,z in xy]+[(c.conjugate()/2,z.conjugate()) for c,z in xy]
    y = [(c/2j,z) for c,z in xy]+[(-c.conjugate()/2j,z.conjugate()) for c,z in xy]
    return [end,charge,x,y]


def covariance(pieces,gates,local,detuning_Hz,spec,sign,mixer,*,shot,white_A_sqrt_Hz):
    """Propagate one diode's noise in the physical I channel, including pre-gate history."""
    if type(shot)!=bool or not 0<=white_A_sqrt_Hz<float("inf"):
        raise ValueError("require boolean shot and nonnegative one-sided white_A_sqrt_Hz")
    rate = 2*pi*spec["bandwidth_Hz"]
    gain = spec["responsivity_A_W"]
    w = -2j*pi*detuning_Hz
    windows = [(g["start_s"],g["end_s"]) for g in gates]
    edges = sorted({t for window in windows for t in window})
    labels = ["end_I_A","integrated_I_C"]
    if mixer is not None:
        labels += ["X_A","Y_A"]
    n = len(labels)*len(gates)
    matrices = {}
    for key in ("shot","white"):
        terms = [[[] for _ in range(n)] for _ in range(n)]
        for left,right,signal in pieces:
            if left>=edges[-1]:
                break
            right = min(right,edges[-1])
            for t in [e for e in edges if left<e<right]+[right]:
                q = 1.602176634e-19 if shot else 0.
                dc = gain*(abs(signal)**2+abs(local)**2)/2+spec.get("dark_A",0.)
                beat = sign*gain*signal.conjugate()*local*exp(w*t)
                # Only the real part survives multiplication by a real kernel product.
                density = ([(q*dc,0),(q*beat,w)] if key=="shot"
                           else [(.5*white_A_sqrt_Hz**2,0)])
                basis = []
                for a,b in windows:
                    basis.extend(_kernels(rate,a,b,t,mixer) if t<=b else [[]]*len(labels))
                for i,row in enumerate(basis):
                    for j in range(i+1):
                        terms[i][j].extend((x*y*d*_integral(z+h+f,t-left)).real
                                           for x,z in row for y,h in basis[j] for d,f in density)
                left = t
        matrix = [[fsum(terms[max(i,j)][min(i,j)]) for i in range(n)] for j in range(n)]
        if not all(isfinite(x) for row in matrix for x in row) or any(matrix[i][i]<0 for i in range(n)):
            return dict(status="noise_unresolved",labels=labels)
        matrices[key] = matrix
    return dict(status="computed",labels=labels,**matrices)


def combine(plus,minus):
    """Difference covariance for statistically independent photodiodes."""
    if plus["status"]!="computed" or minus["status"]!="computed":
        return dict(status="noise_unresolved")
    total = [[fsum(v) for v in zip(*rows)] for rows in
             zip(plus["shot"],plus["white"],minus["shot"],minus["white"])]
    return dict(status="computed",labels=plus["labels"],covariance=total)


def add_rin(total,pieces,gates,local,detuning_Hz,arms,mixer,density):
    """Apply one fractional power fluctuation upstream of both optical paths."""
    if total["status"]!="computed":
        return total
    windows = [(g["start_s"],g["end_s"]) for g in gates]
    edges = sorted({t for window in windows for t in window})
    n = len(total["covariance"])
    terms = [[[] for _ in range(n)] for _ in range(n)]
    w = -2j*pi*detuning_Hz
    for left,right,signal in pieces:
        if left>=edges[-1]:
            break
        right = min(right,edges[-1])
        for t in [e for e in edges if left<e<right]+[right]:
            dc = (abs(signal)**2+abs(local)**2)/2
            beat = signal.conjugate()*local*exp(w*t)/2
            # Combine the two signed responses BEFORE forming the outer product.
            basis = [{} for _ in range(n)]
            for sign,spec in zip((1,-1),arms):
                rate = 2*pi*spec["bandwidth_Hz"]
                gain = spec["responsivity_A_W"]
                light = [(sign*dc,0),(beat,w),(beat.conjugate(),-w)]
                for i,(a,b) in enumerate(windows):
                    if t>b:
                        continue
                    kernels = _kernels(rate,a,b,t,mixer)
                    for j,kernel in enumerate(kernels):
                        row = basis[i*len(kernels)+j]
                        for c,z in kernel:
                            for power,f in light:
                                row.setdefault(z+f,[]).append(c*gain*power)
            for row in basis:
                for key,values in row.items():
                    row[key] = complex(fsum(x.real for x in values),fsum(x.imag for x in values))
            for i,row in enumerate(basis):
                for j in range(i+1):
                    terms[i][j].extend((x*y*_integral(z+h,t-left)).real
                                       for z,x in row.items() for h,y in basis[j].items())
            left = t
    shared = [[.5*density*fsum(terms[max(i,j)][min(i,j)]) for j in range(n)] for i in range(n)]
    if not all(isfinite(x) for row in shared for x in row) or any(shared[i][i]<0 for i in range(n)):
        return dict(status="noise_unresolved")
    return dict(total,shared_rin=shared,covariance=[[x+y for x,y in zip(a,b)]
                for a,b in zip(total["covariance"],shared)])


def spectral_rin(total,pieces,gates,local,detuning_Hz,arms,mixer,*,
                 source,kind,frequency_Hz,psd_Hz_inv,minus_delay_s,nodes,
                 psd_error_Hz_inv=None,outside_variance_max=None):
    """One-sided piecewise-linear band PSD with an excess minus-arm RIN delay."""
    import numpy as np
    if (not isinstance(source,str) or not source.strip() or kind not in ("synthetic","measured","fitted")
            or type(nodes)!=int or nodes<1 or len(frequency_Hz)!=len(psd_Hz_inv) or len(frequency_Hz)<2
            or any(type(x) not in (float,int) or not isfinite(x)
                   for x in [*frequency_Hz,*psd_Hz_inv,minus_delay_s])
            or min(frequency_Hz)<0 or min(psd_Hz_inv)<0
            or any(a>=b for a,b in zip(frequency_Hz,frequency_Hz[1:]))):
        raise ValueError("require sourced increasing nonnegative Hz, one-sided PSD, finite delay and positive nodes")
    if psd_error_Hz_inv is not None and (len(psd_error_Hz_inv)!=len(frequency_Hz)
            or any(type(x) not in (int,float) or not 0<=x<float("inf") for x in psd_error_Hz_inv)):
        raise ValueError("give one finite nonnegative absolute PSD error per frequency")
    if outside_variance_max is not None and (type(outside_variance_max) not in (int,float)
            or not 0<=outside_variance_max<float("inf")):
        raise ValueError("supply a nonnegative integrated out-of-band fractional variance")
    if total["status"]!="computed":
        return total
    windows = [(g["start_s"],g["end_s"]) for g in gates]
    edges = sorted({t for window in windows for t in window})
    size = len(total["labels"])
    w = -2j*pi*detuning_Hz
    # Each time segment ends at a gate edge or field change. Integrate the
    # response to a Fourier component of the stationary fractional source.
    terms = [[] for _ in total["covariance"]]
    for left,right,signal in pieces:
        if left>=edges[-1]:
            break
        right = min(right,edges[-1])
        for t in [e for e in edges if left<e<right]+[right]:
            dc = (abs(signal)**2+abs(local)**2)/2
            beat = signal.conjugate()*local*exp(w*t)/2
            for sign,spec,delay in zip((1,-1),arms,(0.,minus_delay_s)):
                rate = 2*pi*spec["bandwidth_Hz"]
                gain = spec["responsivity_A_W"]
                light = [(sign*dc,0),(beat,w),(beat.conjugate(),-w)]
                for i,(a,b) in enumerate(windows):
                    if t>b:
                        continue
                    for j,kernel in enumerate(_kernels(rate,a,b,t,mixer)):
                        terms[i*size+j].extend((c*gain*power,z+f,t-delay,t-left)
                                               for c,z in kernel for power,f in light if power)
            left = t

    def integrate(order,errors=False):
        roots,weights = np.polynomial.legendre.leggauss(order)
        matrix = np.zeros((len(terms),len(terms)))
        radius = np.zeros_like(matrix)
        for i,(a,b) in enumerate(zip(frequency_Hz,frequency_Hz[1:])):
            for root,weight in zip(roots,weights):
                u = (1+float(root))/2
                omega = 2j*pi*(a+(b-a)*u)
                density = (1-u)*psd_Hz_inv[i]+u*psd_Hz_inv[i+1]
                response = []
                for row in terms:
                    parts = [c*exp(omega*t)*_integral(z+omega,width) for c,z,t,width in row]
                    response.append(complex(fsum(x.real for x in parts),fsum(x.imag for x in parts)))
                kernel = weight*(b-a)/2*np.outer(response,np.conj(response)).real
                matrix += density*kernel
                if errors and psd_error_Hz_inv is not None:
                    radius += abs(kernel)*((1-u)*psd_error_Hz_inv[i]+u*psd_error_Hz_inv[i+1])
        return matrix,radius

    coarse,_ = integrate(nodes)
    fine,radius = integrate(2*nodes,True)
    covariance = total["covariance"]+fine
    if not np.isfinite(covariance).all() or not np.isfinite(coarse).all():
        return dict(status="noise_unresolved")
    # 2*nodes Gauss integrates a linear PSD times the Taylor polynomial
    # through degree 4*nodes-2. Bound both integral and positive rule errors.
    from math import lgamma,log,exp as real_exp
    magnitude = [fsum(abs(c)*_integral(z.real,width).real
                      for c,z,_,width in row) for row in terms]
    span = (max((t for row in terms for _,_,t,_ in row),default=0.)
            -min((t-width for row in terms for _,_,t,width in row),default=0.))
    order = 4*nodes-1
    peak = [a+b for a,b in zip(psd_Hz_inv,psd_error_Hz_inv or [0]*len(frequency_Hz))]
    def remainder(width):
        arg = pi*width*span
        return real_exp(min(0.,order*log(arg)-lgamma(order+1))) if arg else 0.
    scale = fsum((b-a)*(p+q)*remainder(b-a)
                 for a,b,p,q in zip(frequency_Hz,frequency_Hz[1:],peak,peak[1:]))
    bound = scale*np.outer(magnitude,magnitude)
    if not np.isfinite(bound).all():
        return dict(status="noise_unresolved")
    extra = dict(rin_quadrature_radius=bound.tolist())
    if psd_error_Hz_inv is not None or outside_variance_max is not None:
        extra.update(rin_calibration_radius=radius.tolist(),rin_outside_radius=None)
        if outside_variance_max is not None:
            outside = outside_variance_max*np.outer(magnitude,magnitude)
            extra.update(rin_outside_radius=outside.tolist())
            upper = covariance+radius+outside+bound
            lower = covariance-radius-outside-bound
            diag = np.diag_indices_from(lower)
            lower[diag] = np.maximum(np.asarray(total["covariance"])[diag],(covariance-radius-bound)[diag])
            if not np.isfinite(upper).all() or not np.isfinite(lower).all():
                return dict(status="noise_unresolved")
            extra.update(covariance_min=lower.tolist(),covariance_max=upper.tolist())
        elif not np.isfinite(radius).all():
            return dict(status="noise_unresolved")
    return dict(total,**extra,shared_rin=fine.tolist(),covariance=covariance.tolist(),
                rin_quadrature_change=(fine-coarse).tolist(),rin_band_Hz=[frequency_Hz[0],frequency_Hz[-1]])
