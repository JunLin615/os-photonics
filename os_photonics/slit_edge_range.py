"""Continuous annular and pixel response at fixed radial parameters (python-flint)."""
from itertools import product
from flint import acb,arb,ctx
from .radial_enclosure import _angular_series,_complex,_real
from .radius_field import _moments


def envelope(result,*,limits_deg,errors_deg,sign,linear,quadratic,bits=224):
    """Enclose coherent means by the convex hull of corner balls plus a disk.

    Pass unaltered radial_enclosure.enclose output. The response is
    1 + linear P1(u) + quadratic P2(u) in normalized solid-angle coordinates,
    without conjugation. Inputs use decimal strings or integers, complex
    values as pairs. sign=+1 at the forward and -1 at the backward pole.
    """
    if type(bits) is not int or not 96<=bits<=512 or type(sign) is not int or sign not in (-1,1):
        raise ValueError("require supported precision and pole sign")
    with ctx.workprec(bits):
        a,b = map(_real,limits_deg)
        u,v = map(_real,errors_deg)
        if not (u>=0 and v>=0 and 0<=a-u and a+u<b-v and b+v<=90):
            raise ValueError("edge ranges must be ordered within a hemisphere")
        p,q = map(_complex,(linear,quadratic))
        # Integral against du/2 of P_l times the normalized response.
        moments = (1,p/3,q/5)
        mass = 1+abs(p)+abs(q)
        series = _angular_series(result["driven"])[0]
        tail = arb(0,mass*result["amplitude_tail"])
        def edge(t,e):
            return [((t+s*e)*arb.pi()/180).cos() for s in (-1,1)]
        left,right = edge(a,u),edge(b,v)
        corners = []
        for x,y in product(left,right):
            rows = _moments(sign*(x+y)/2,sign*(x-y)/2,len(series)-1)
            value = sum(c*sum(w*z for w,z in zip(row,moments)) for row,c in zip(rows,series))
            corners.append(value+acb(tail,tail))
        # Each partial derivative of mu wrt an edge cosine has modulus <=1.
        # Tensor linear interpolation adds the two one-dimensional errors.
        curvature = sum(abs(c)*m*m*(m*m-1)/3 for m,c in enumerate(series))
        # Square by multiplication, including intervals that straddle zero.
        span2 = sum((x-y)*(x-y) for x,y in (left,right))
        remainder = (mass*curvature*span2/8).upper()
        if not all(x.is_finite() for x in [*corners,remainder]):
            raise ArithmeticError("unresolved edge interpolation")
        return corners,remainder


def pixel(result,*,channel,center_deg,half_deg,center_error_deg,half_error_deg,
          weights,slope,bits=224):
    """Coherent S1 or S2 over equal polar bins with per-bin linear profile.

    weights are integrated complex amplitudes. Each is modulated by
    1 + slope*u with u running from -1 to +1 inside that bin. No conjugation.
    Use decimal pairs and unmodified radial_enclosure.enclose data.
    """
    if type(bits) is not int or not 96<=bits<=512 or channel not in ("S1","S2"):
        raise ValueError("require supported precision and S1 or S2")
    with ctx.workprec(bits):
        a,h,da,dh = map(_real,(center_deg,half_deg,center_error_deg,half_error_deg))
        if not (da>=0 and dh>=0 and h>dh and a-da>=h+dh and a+da+h+dh<=180):
            raise ValueError("require positive pixel widths within the polar range")
        bins = list(map(_complex,weights))
        n = len(bins)
        if not n:
            raise ValueError("expected integrated bin weights")
        ramp = _complex(slope)
        mass = sum(map(abs,bins))*(1+abs(ramp))
        series = _angular_series(result["driven"])[int(channel=="S2")]
        rad = arb.pi()/180
        tail = arb(0,mass*result["amplitude_tail"])
        corners = []
        for s,t in product((-1,1),repeat=2):
            center = (a+s*da)*rad
            half = (h+t*dh)*rad
            value = sum(bins)*series[0]
            for m,c in enumerate(series[1:],1):
                x = m*half/n
                sinc = x.sin()/x
                first = (sinc-x.cos())/x
                for j,w in enumerate(bins):
                    phase = m*center+(2*j+1-n)*x
                    value += w*c*(phase.cos()*sinc-ramp*phase.sin()*first)
            corners.append(value+acb(tail,tail))
        # The angle is center + half*t, |t|<=1, hence both pure
        # second derivatives of harmonic m are bounded by m^2 in radians.
        curvature = sum(abs(c)*m*m for m,c in enumerate(series))
        pad = (mass*curvature*(da*da+dh*dh)*rad*rad/2).upper()
        if not all(z.is_finite() for z in [*corners,pad]):
            raise ArithmeticError("unresolved pixel integral")
        return corners,pad
