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
