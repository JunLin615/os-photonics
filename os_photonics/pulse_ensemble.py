"""Fit synchronous complex polarimetry and propagate a pulse through an ensemble."""
import json
import numpy as np


def _complex(rows,shape):
    a = np.asarray(rows)
    if a.dtype.kind not in "iuf" or a.shape!=(*shape,2) or not np.isfinite(a).all():
        raise ValueError("require finite real and imaginary pairs with matching dimensions")
    return a[...,0]+1j*a[...,1]


def _grid(n,omega0_rad_fs,domega_rad_fs):
    if (not 3<=n<=1024 or any(type(f) not in (float,int) or not np.isfinite(f) or f<=0
                             for f in (omega0_rad_fs,domega_rad_fs))):
        raise ValueError("use a positive pulse frequency grid with 3 to 1024 bins")
    omega = omega0_rad_fs+(np.arange(n)-n//2)*domega_rad_fs
    if omega[0]<=0 or not np.all(np.diff(omega)>0):
        raise ValueError("require increasing positive frequencies")
    return omega


def fit(*,source,clock,planes,omega0_rad_fs,domega_rad_fs,trials,fit_bins=None):
    """Recover a Jones spectrum per realization from synchronized probe pairs."""
    if not trials or not all(isinstance(s,str) and s.strip() for s in (source,clock,planes)):
        raise ValueError("identify the source, common phase clock, port planes and trials")
    n = len(trials[0]["incident"])
    omega = _grid(n,omega0_rad_fs,domega_rad_fs)
    bins = list(range(n)) if fit_bins is None else list(fit_bins)
    if (not bins or bins[0]!=0 or bins[-1]!=n-1 or any(type(i)!=int for i in bins)
            or any(i>=j for i,j in zip(bins,bins[1:]))):
        raise ValueError("fit increasing bin indices including both endpoints")
    models = []
    names = set()
    for row in trials:
        name,weight = row["id"],row["weight"]
        if (not isinstance(name,str) or not name.strip() or name in names or
                type(weight) not in (float,int) or not np.isfinite(weight) or weight<=0):
            raise ValueError("use distinct realizations with positive weights")
        names.add(name)
        count = len(row["incident"][0])
        if count<2:
            raise ValueError("need two independent input polarizations")
        x,y = (_complex(row[k],(n,count,2)) for k in ("incident","outgoing"))
        matrices,conditions = [],[]
        for i in bins:
            a,_,rank,s = np.linalg.lstsq(x[i],y[i],rcond=None)
            if rank<2:
                return dict(status="unresolved",reason="polarization_rank",id=name,bin=i)
            matrices.append(a.T)
            conditions.append(float(s[0]/s[1]))
        J = np.empty((n,2,2),complex)
        for a,b in np.ndindex(2,2):
            J[:,a,b] = np.interp(omega,omega[bins],[v[a,b] for v in matrices])
        error = np.linalg.norm(np.einsum("nij,nkj->nki",J,x)-y,axis=(1,2))
        models.append(dict(id=name,weight=weight,condition=conditions,
                           residual_sqrt_J_m=error.tolist(),
                           max_amplitude_gain=float(np.linalg.svd(J,compute_uv=False).max()),
                           jones=np.stack((J.real,J.imag),axis=-1).tolist()))
    result = dict(status="fitted",source=source,clock=clock,planes=planes,
                  omega0_rad_fs=omega0_rad_fs,domega_rad_fs=domega_rad_fs,
                  fit_bins=bins,holdout_bins=sorted(set(range(n))-set(bins)),trials=models)
    json.dumps(result,allow_nan=False)
    return result


def propagate(model,*,amplitudes,omega0_rad_fs,domega_rad_fs):
    """Average Stokes signals after coherent synthesis within each realization."""
    n = len(amplitudes)
    _grid(n,omega0_rad_fs,domega_rad_fs)
    if (model["status"]!="fitted" or omega0_rad_fs!=model["omega0_rad_fs"]
            or domega_rad_fs!=model["domega_rad_fs"]):
        raise ValueError("require a fitted response on this exact pulse grid")
    x = _complex(amplitudes,(n,2))
    period = 2*np.pi/domega_rad_fs
    weights = np.array([row["weight"] for row in model["trials"]],dtype=float)
    if not len(weights) or not np.isfinite(weights).all() or min(weights)<=0:
        raise ValueError("invalid trial weights")
    weights /= weights.max()
    weights /= weights.sum()
    signal = np.zeros((4,n))
    energy = 0.
    for row,w in zip(model["trials"],weights):
        y = np.einsum("nij,nj->ni",_complex(row["jones"],(n,2,2)),x)
        energy += w*np.vdot(y,y).real
        field = np.fft.fft(np.fft.ifftshift(y,axes=0),axis=0)
        u,v = np.fft.fftshift(field,axes=0).T/np.sqrt(period*1e-15)
        a,b,c = abs(u)**2,abs(v)**2,u*v.conj()
        signal += w*np.array([a+b,a-b,2*c.real,2*c.imag])
    result = dict(source=model["source"],clock=model["clock"],planes=model["planes"],
                  time_fs=((np.arange(n)-n//2)*period/n).tolist(),
                  stokes_W_m=signal.T.tolist(),energy_J_m=float(energy),
                  parseval_error_J_m=float(signal[0].sum()*period*1e-15/n-energy))
    json.dumps(result,allow_nan=False)
    return result


def validate(model,*,source,clock,planes,amplitudes,omega0_rad_fs,domega_rad_fs,
             observations,limits_W_m):
    """Challenge a frozen ensemble with disjoint, directly observed output pulses."""
    if (not isinstance(source,str) or not source.strip() or not observations
            or clock!=model["clock"] or planes!=model["planes"]):
        raise ValueError("identify independent observations with matching clock and planes")
    predicted = propagate(model,amplitudes=amplitudes,omega0_rad_fs=omega0_rad_fs,
                          domega_rad_fs=domega_rad_fs)
    limits = np.asarray(limits_W_m)
    if (limits.shape!=(4,) or limits.dtype.kind not in "iuf"
            or not np.isfinite(limits).all() or np.any(limits<0)):
        raise ValueError("set four absolute Stokes error limits in W/m")
    n = len(amplitudes)
    period_s = 2*np.pi/domega_rad_fs*1e-15
    names = {row["id"] for row in model["trials"]}
    weights = np.asarray([row["weight"] for row in observations])
    if weights.dtype.kind not in "iuf" or not np.isfinite(weights).all() or min(weights)<=0:
        raise ValueError("positive holdout weights required")
    weights = weights/weights.max()
    observed = np.zeros((n,4))
    radius = np.zeros(n)
    energy = 0.
    for row,w in zip(observations,weights/weights.sum()):
        name = row["id"]
        if not isinstance(name,str) or not name.strip() or name in names:
            raise ValueError("holdout ids must be unique and distinct from training")
        names.add(name)
        y = _complex(row["outgoing"],(n,2))
        noise = np.asarray(row["error_sqrt_J_m"])
        if (noise.shape!=(n,) or noise.dtype.kind not in "iuf"
                or not np.isfinite(noise).all() or np.any(noise<0)):
            raise ValueError("give a nonnegative Euclidean field error per bin")
        field = np.fft.fftshift(np.fft.fft(np.fft.ifftshift(y,axes=0),axis=0),axes=0)
        u,v = field.T/np.sqrt(period_s)
        a,b,c = abs(u)**2,abs(v)**2,u*v.conj()
        observed += w*np.array([a+b,a-b,2*c.real,2*c.imag]).T
        energy += w*np.vdot(y,y).real
        # Every Stokes quadratic form has operator norm one. Allow aligned errors.
        delta = noise.astype(float).sum()/np.sqrt(period_s)
        radius += w*delta*(2*np.sqrt(a+b)+delta)
    residual = np.asarray(predicted["stokes_W_m"])-observed
    low = np.maximum(0.,abs(residual)-radius[:,None]).max(axis=0)
    high = (abs(residual)+radius[:,None]).max(axis=0)
    status = "fail" if np.any(low>limits) else "pass" if np.all(high<=limits) else "unresolved"
    result = dict(status=status,source=source,prediction=predicted,limits_W_m=limits.tolist(),
                  ids=[r["id"] for r in observations],observed_energy_J_m=float(energy),
                  observed_stokes_W_m=observed.tolist(),residual_W_m=residual.tolist(),
                  noise_radius_W_m=radius.tolist(),peak_abs_error_W_m=np.stack((low,high),axis=1).tolist())
    json.dumps(result,allow_nan=False)
    return result
