"""One-sided raw field support for a stationary four-step sequence."""
from cmath import exp
from math import radians,log
from .count_limits import _mean_interval


def _weights(u,steps):
    # Sum b_j Re(v exp(-i t_j)) = Re(u v), with opposite coefficients
    # cancelling the constant part of unbalanced four-step differences.
    a,b = steps[0]-steps[2],steps[1]-steps[3]
    det = (a.conjugate()*b).imag
    if abs(det)<1e-10:
        return None
    x = (u.conjugate()*b).imag/det
    y = (a.conjugate()*u).imag/det
    return x,y,-x,-y


def support(readings,centers,radii,factors,alpha):
    """Inputs already validated by slit_ports.disk. Same simultaneous count event."""
    lower = center = width = residual = 0.
    derivatives = [0.]*4
    angle = reference = 0.
    risk = alpha/len(readings)
    for row,y,e,w in zip(readings,centers,radii,factors):
        ports = row["ports"]
        limits = ports.get("uncertainty") or dict(gain=0,reference=0,transfer=0,step_rad=0)
        angle = max(angle,limits["step_rad"])
        reference = max(reference,limits["reference"])
        z = complex(*ports["transfer"])
        directions = [exp(-1j*radians(t)) for t in ports["steps_deg"]]
        weights = _weights(w/z,directions)
        if weights is None:
            return None
        frame = ports["frame"]
        denominator = 2*frame["events_per_unit"]*frame["reference"]
        center += (w*y).real
        width += abs(w)*e
        # Mean relative port gain and complex transfer can vary by frame.
        g,t = limits["gain"],limits["transfer"]
        defect = g+t+g*t
        span = abs(y)+e
        residual += abs(w)*span*defect
        for j,(b,d,pair) in enumerate(zip(weights,directions,frame["counts"])):
            for sign,n,gain in zip((1,-1),pair,ports["gains"]):
                lo,hi = _mean_interval(n,log(16/risk))
                lower += min(sign*b*lo,sign*b*hi)/(gain*denominator)
            # The phase derivative is shared across frames at this step.
            derivatives[j] += b*(z*y*d).imag
            residual += abs(b*z)*(limits["step_rad"]*(e+span*defect)
                                   +limits["step_rad"]**2*(1+defect)*span/2)
    # Charge the common fractional reference shift on the signed sum.
    cost = reference*(abs(center)+width)+(1+reference)*(residual+angle*sum(map(abs,derivatives)))
    return max(0.,center-lower+cost)
