"""A two-spot, three-line simultaneous primary-share and throughput budget."""
from itertools import product
import numpy as np


def limit(*, depths_nm, transmission, node_error, interpolation_error, electron_weights,
          ceiling, signal_floor):
    """Equal powers, left allocation (0,.5,1), first line target.

    Input arrays are (line, spot, depth), with left before right. Supply
    nonnegative uniform per-channel errors broadcastable to that shape.
    """
    h, y, e, b, w = (np.asarray(z,float) for z in
                     (depths_nm,transmission,node_error,interpolation_error,electron_weights))
    if (h.ndim != 1 or len(h) < 2 or h[0] <= 0 or np.any(np.diff(h) <= 0)
            or y.shape != (3,2,len(h)) or w.shape != (3,) or np.any(w <= 0)
            or not 0 < ceiling < 1 or not 0 < signal_floor < 1 or np.any(e < 0) or np.any(b < 0)
            or not all(np.isfinite(v).all() for v in (h,y,e,b,w))):
        raise ValueError("invalid strip samples, errors or criteria")
    if not np.all(y-e-b > 0):
        return dict(status="unresolved", reason="need positive count lower bounds")

    def first(error):
        # Nonnegative margins. Each endpoint score is affine in radius.
        candidates = []
        for key,k,offset in (("share",w*np.array([ceiling-1,ceiling,ceiling]),0.),
                             ("signal",np.array([0.,.5,.5]),-signal_floor)):
            score = k[:,None,None]*y-abs(k[:,None,None])*error
            delta = score[:,0]-score[:,1]
            nominal = offset+score[:,1].sum(0)+.5*delta[1]+delta[2]
            if nominal.min() < 0:
                return dict(radius=0., criterion=key, depth_nm=float(h[nominal.argmin()]),
                            direction=[0,0,0], nominal=False)
            # The middle deviation is the difference of two values
            # in [0,r], automatically respecting its own absolute bound.
            for u,v in product((0,1),repeat=2):
                direction = [u,v-u,-v]
                slope = np.asarray(direction)@delta
                roots = np.divide(nominal,-slope,out=np.full_like(slope,np.inf),where=slope<0)
                j = roots.argmin()
                if roots[j] < .5:
                    candidates.append(dict(radius=float(roots[j]),criterion=key,
                                           depth_nm=float(h[j]),direction=direction,nominal=True))
        return min(candidates,key=lambda r:r["radius"]) if candidates else dict(
            radius=.5,criterion="domain",nominal=True)

    safe = first(e+b)
    upper = first(-e)
    if not upper["nominal"]:
        return dict(status="nominal_excluded",upper=upper)
    if not safe["nominal"]:
        return dict(status="unresolved",upper=upper)
    return dict(status="bounded",safe=safe,upper=upper)
