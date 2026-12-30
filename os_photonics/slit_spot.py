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
