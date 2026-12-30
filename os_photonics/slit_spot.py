"""Transfer a finite split-detector Gaussian centroid to polar slit pointing."""
from math import erf,sqrt
from .complex_gain import _real
from .slit_energy import monitor


def calibrate(*,left,right,sigma_deg,extent_deg,transfer_deg,prior_deg,risk,matched):
    """Each port is an independently calibrated light/dark record."""
    if (_real(sigma_deg)<=0 or _real(transfer_deg)<0 or _real(prior_deg)<0
            or prior_deg+transfer_deg>4*sigma_deg
            or (extent_deg is not None and _real(extent_deg)<_real(sigma_deg)/4)):
        raise ValueError("require positive Gaussian sigma, span at least sigma/4 and search within 4 sigma")
    if matched is not True:
        return dict(status="unresolved",reason="require matched Gaussian pointing calibration")
    ports = [monitor(**port,risk=risk) for port in (left,right)]
    for q in ports:
        if q["status"]!="bounded":
            return q
    (a,b),(c,d) = [q["energy"] for q in ports]
    # Ratio of collected right light to total collected light. The
    # incident flux, including the fraction lost outside the sensor,
    # need not be known. Pad for floating CDF subtraction in this domain.
    lo,hi = max(0.,c/(c+b)-2e-10),min(1.,d/(d+a)+2e-10)
    def fraction(t):
        scale = sqrt(2)*sigma_deg
        center = erf(t/scale)
        if extent_deg is None:
            return (1+center)/2
        right = erf((extent_deg-t)/scale)+center
        left = erf((extent_deg+t)/scale)-center
        return right/(left+right)
    # d log(R/L)/dt = (mean_right - mean_left)/sigma² > 0.
    width = prior_deg+transfer_deg
    if fraction(-width)>hi or fraction(width)<lo:
        return dict(status="incompatible",reason="spot outside prior and transfer")
    def endpoint(y,upper):
        l,h = -width,width
        for _ in range(55):
            mid = (l+h)/2
            if fraction(mid)<y:
                l = mid
            else:
                h = mid
        return h if upper else l
    low,high = endpoint(lo,False),endpoint(hi,True)
    return dict(status="bounded",right_fraction=[lo,hi],spot_deg=[low,high],
                offset_deg=[max(-prior_deg,low-transfer_deg),min(prior_deg,high+transfer_deg)])


def _mass(a,b,left,right,low,high):
    """Gaussian probability extrema over mean and width intervals."""
    from math import log
    def value(t,s):
        return (erf((b-t)/(sqrt(2)*s))-erf((a-t)/(sqrt(2)*s)))/2
    # At any fixed sigma the mass decreases with distance from the center.
    center = (a+b)/2
    near = max(left,min(center,right))
    far = left if center-left>right-center else right
    lower = min(value(far,low),value(far,high))
    upper = max(value(near,low),value(near,high))
    # Outside the bin the width derivative can change sign once (+ to -).
    if near<a or near>b:
        u,v = sorted((abs(a-near),abs(b-near)))
        if u==v:
            return 0.,1.
        peak = sqrt((v-u)*(v+u)/(2*log(v/u)))
        if low<peak<high:
            upper = max(upper,value(near,peak))
    return max(0.,lower-1e-12),min(1.,upper+1e-12)


def profile(*,edges_deg,ports,width_deg,transfer_deg,prior_deg,risk,matched,
            resolution_deg,budget=8192,split_only=False):
    """Outer hull of means and standard deviations with one unknown incident flux."""
    from collections import deque
    low,high = width_deg
    if (not 2<=len(ports)<=64 or len(edges_deg)!=len(ports)+1
            or any(_real(x)>=_real(y) for x,y in zip(edges_deg,edges_deg[1:]))
            or not 0<_real(low)<=_real(high) or _real(prior_deg)<0 or _real(transfer_deg)<0
            or type(budget) is not int or not 1<=budget<=1000000
            or _real(resolution_deg)<=0 or type(split_only) is not bool):
        raise ValueError("expected ordered bins, positive widths and finite search settings")
    if matched is not True:
        return dict(status="unresolved",reason="require matched Gaussian profile")
    span = prior_deg+transfer_deg
    if max(abs(edges_deg[0]),abs(edges_deg[-1]),span)>8*low:
        raise ValueError("keep edges and centroid prior within eight minimum widths")
    signals = []
    for port in ports:
        out = monitor(**port,risk=risk)
        if out["status"]!="bounded":
            return out
        signals.append(out["energy"])
    if split_only:
        if 0 not in edges_deg[1:-1]:
            raise ValueError("split control requires zero edge")
        i = edges_deg.index(0)
        signals = [[sum(x) for x in zip(*group)] for group in (signals[:i],signals[i:])]
        edges_deg = [edges_deg[0],0,edges_deg[-1]]
    def possible(box):
        lo,hi = 0.,float("inf")
        for x,y,(a,b) in zip(edges_deg,edges_deg[1:],signals):
            p,q = _mass(x,y,*box)
            lo = max(lo,a/q)
            if p>0:
                hi = min(hi,b/p)
            if hi<lo:
                return False
        return True
    queue = deque([(-span,span,low,high)])
    kept = []
    steps = 0
    while queue and steps<budget:
        box = queue.popleft()
        steps += 1
        if not possible(box):
            continue
        a,b,u,v = box
        if max(b-a,v-u)<=resolution_deg:
            kept.append(box)
        elif b-a>v-u:
            m = (a+b)/2
            queue.extend(((a,m,u,v),(m,b,u,v)))
        else:
            m = (u+v)/2
            queue.extend(((a,b,u,m),(a,b,m,v)))
    kept.extend(queue)
    if not kept:
        return dict(status="incompatible",reason="empty Gaussian profile hull",tested=steps)
    a = min(box[0] for box in kept)
    b = max(box[1] for box in kept)
    return dict(status="bounded",spot_deg=[a,b],
                width_deg=[min(box[2] for box in kept),max(box[3] for box in kept)],
                offset_deg=[max(-prior_deg,a-transfer_deg),min(prior_deg,b+transfer_deg)],
                tested=steps,pending=len(queue),retained=len(kept))
