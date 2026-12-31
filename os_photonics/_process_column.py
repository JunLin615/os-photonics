"""Layer means for a one-dimensional thermal column with contact jumps."""
from math import fsum
from .process_table import _power


def _scan(resistance,contacts,watts,start,fraction):
    """Face coordinate and accumulated weighted sources, excluding own layer."""
    x = start
    total = 0
    result = []
    for r,p,c in zip(resistance,watts,contacts+[0]):
        result.append((x,total))
        total += p*(x+r*fraction)
        x += r+c
    return result


def _image(resistance,contacts,watts,front,rear,uniform,end,denominator):
    if front is None:
        return _image(resistance[::-1],contacts[::-1],watts[::-1],
                      rear,None,uniform,end,denominator)[::-1]
    fraction = .5 if uniform else end
    left = _scan(resistance,contacts,watts,front,fraction)
    right = _scan(resistance[::-1],contacts[::-1],watts[::-1],rear or 0,fraction)[::-1]
    out = []
    if rear is None:
        beyond = 0
        for (a,u),r,p in reversed(list(zip(left,resistance,watts))):
            own = a+r*(1/3 if uniform else end/2)
            out.append(_power(u+p*own+beyond*(a+r/2)))
            beyond += p
        return out[::-1]
    for (a,u),(b,v),r,p in zip(left,right,resistance,watts):
        # Multiply the Green function by the total resistance first.
        # All resulting coefficients are nonnegative at any source depth.
        if uniform:
            own = a*b+(a+b)*r/3+r*r/12
        elif end==0:
            own = a*b+min(a,b)*r/2
        else:
            t = (b+r/2)/(a+b+r)
            own = a*b+r*(b*t*(1-t/2)+a*(1-t*t)/2+r*t*(1-t)/2)
        out.append(_power((u*(b+r/2)+v*(a+r/2)+p*own)/denominator))
    return out


def rise(*,thickness_nm,power_W,area_m2,conductivity_W_mK,contacts_K_W,front_K_W,rear_K_W,
         profile="arbitrary"):
    """Input thickness and power intervals in physical front-to-rear order."""
    n = len(thickness_nm)
    if (not _power(area_m2) or len(conductivity_W_mK)!=n or len(contacts_K_W)!=n-1
            or front_K_W is None and rear_K_W is None or profile not in ("uniform","arbitrary")):
        raise ValueError("give one column with a thermal sink and one contact per interface")
    for k in [*contacts_K_W,front_K_W,rear_K_W]:
        if k is not None:
            _power(k)
    if any(c is None for c in contacts_K_W) or any(not _power(k) for k in conductivity_W_mK):
        raise ValueError("require finite contacts and positive thermal conductivity")
    contacts = list(contacts_K_W)
    fixed = fsum(contacts+[front_K_W or 0,rear_K_W or 0])
    r = [[_power(d[i]*1e-9/area_m2/k) for d,k in zip(thickness_nm,conductivity_W_mK)]
         for i in (0,1)]
    if not fixed+fsum(r[0]):
        raise ValueError("need positive total resistance")
    sides = [_image(r[i],contacts,[p[i] for p in power_W],front_K_W,rear_K_W,
                    profile=="uniform",i,fixed+fsum(r[1-i])) for i in (0,1)]
    return [list(pair) for pair in zip(*sides)]
