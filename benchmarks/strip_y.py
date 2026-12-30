"""Synthetic D510, coherent glass returns, incoherent spots, unbounded y."""
import argparse
from cmath import exp as phasor
from math import asin, ceil, cos, erf, exp, pi, radians, sin, sqrt

# Vacuum nm, external angle, local polarization, left power fraction, QE.
LINES = ((532, 50, "p", 1., .8), (650, 40, "s", .5, .4), (800, 45, "p", 0., .2))


def gauss(a, b, panels):
    rule = ((.1834346424956498, .362683783378362),
            (.525532409916329, .3137066458778873),
            (.7966664774136267, .2223810344533745),
            (.9602898564975363, .1012285362903763))
    step = (b-a)/panels
    for j in range(panels):
        for x, w in rule:
            for sign in (-1, 1):
                yield a+(j+.5+sign*x/2)*step, w*step/2


def paths(line, depth, v, panels, first_only=False, demodulate=False):
    """Rear-plane path correlations at a fixed v = ky/k0. x is in mm."""
    wavelength, angle, pol, left, _ = line
    u, k = sin(radians(angle)), 2*pi/wavelength

    def z(n):
        return sqrt(n*n-u*u-v*v)

    def admittance(n):
        return z(n) if pol == "s" else n*n/z(n)

    delta = (550-wavelength)*(.0001 if wavelength < 550 else .02/350)
    layers = [(admittance(n+delta), k*z(n+delta)*510/4/sqrt(n*n-.5))
              for n in (2.15, 1.45)*8]
    air, glass = admittance(1), admittance(1.52)
    layers.append((glass, 0.))
    rear = (glass-air)/(glass+air)
    hop = depth*1e-6*u/z(1.52)
    propagation = 1. if demodulate else phasor(1j*k*depth*z(1.52))

    def film(x):
        # Cascade unit-flux Fresnel ports and phase delays from air to glass.
        y, t, reverse = air, 1., 0.
        for next_y, phase in layers:
            r = (y-next_y)/(y+next_y)
            p = phasor(1j*phase*(1+.01*x))
            den = 1-r*reverse
            t = t*sqrt(1-r*r)*p/den
            reverse = (reverse-r)*p*p/den
            y = next_y
        assert abs(abs(t)**2+abs(reverse)**2-1) < 1e-10
        return t, reverse

    # Positive x drift. Split whenever another order can reach the back.
    cuts = [1.]
    offset = hop
    while offset < 2:
        cuts.append(-1+offset)
        if first_only:
            break
        offset += 2*hop
    cuts.sort()
    coeff = [0j]*(len(cuts)-1)
    for j, (a, b) in enumerate(zip(cuts, cuts[1:])):
        for X, weight in gauss(a, b, panels):
            gain = propagation*sqrt(1-rear*rear)
            amplitudes = []
            for m in range(j+1):
                x = X-(2*m+1)*hop
                t, reverse = film(x)
                amplitudes.append((t*gain, exp(-((x+.7)/.3)**2), exp(-((x-.7)/.3)**2)))
                gain *= reverse*rear*propagation**2
            for i, (p, l, r) in enumerate(amplitudes):
                for m, (q, ll, rr) in enumerate(amplitudes[:i+1]):
                    overlap = left*l*ll+(1-left)*r*rr
                    coeff[i-m] += (1 if i == m else 2)*p*q.conjugate()*overlap*weight*sqrt(2/pi)/.3
    return coeff


def transport_mix(angle,v):
    """Power in the other local polarization after shortest rotation."""
    h,u = cos(radians(angle)),sin(radians(angle))
    w = sqrt(h*h-v*v)
    r = sqrt(u*u+v*v)
    old,new = (u,0.,h),(u,v,w)
    local_p,local_s = (u*w/r,v*w/r,-r),(-v/r,u/r,0.)
    def dot(x,y):
        return sum(a*b for a,b in zip(x,y))
    def rotate(e):
        factor = dot(e,new)/(1+dot(old,new))
        return tuple(a-factor*(b+c) for a,b,c in zip(e,old,new))
    p,s = rotate((h,0.,-u)),rotate((0.,1.,0.))
    assert max(abs(dot(p,s)),abs(dot(p,new)),abs(dot(s,new)))<1e-12
    cross = dot(p,local_s)**2
    assert abs(cross+dot(p,local_p)**2-1)<1e-12
    assert abs(cross-dot(s,local_p)**2)<1e-12
    return cross


def angular_returns(line, depth, waist, panels=16, refinement=1, rotate=False):
    """Integrate all path lags over the propagating angular spectrum."""
    wavelength, angle, *_ = line
    limit = cos(radians(angle))
    k = 2*pi/wavelength
    b = sqrt(1.52**2-sin(radians(angle))**2)
    L = k*waist
    end = asin(min(1.,9/(L*limit)))
    retained = erf(L*limit*sin(end)/sqrt(2))
    n = len(paths(line,depth,0.,3))
    # Four interior interpolation points avoid the grazing endpoint.
    nodes = (.125,.375,.625,.875)
    total = diagonal = 0.
    readings = []
    for j in range(panels):
        width = end/panels
        rows,alternatives = [],[]
        for x in nodes:
            v = limit*sin(width*(j+x))
            row = paths(line,depth,v,3*refinement,demodulate=True)
            if rotate:
                opposite = (*line[:2],"s" if line[2]=="p" else "p",*line[3:])
                other = paths(opposite,depth,v,3*refinement,demodulate=True)
                alternatives.append(other+[0j]*(n-len(other)))
            rows.append(row+[0j]*(n-len(row)))
        # Bound phase advance of the highest lag across each subpanel.
        cap = limit*sin(width*(j+1))
        slope = 2*(n-1)*k*depth*cap*limit*cos(width*j)/sqrt(b*b-cap*cap)
        count = 1+ceil(width*slope/6)*refinement
        for x,w in gauss(0.,1.,count):
            s = width*(j+x)
            v = limit*sin(s)
            weight = w*width*L*limit*cos(s)*sqrt(2/pi)*exp(-.5*(v*L)**2)/retained
            z = phasor(2j*k*depth*sqrt(b*b-v*v))
            a = 4*x-.5
            basis = [-(a-1)*(a-2)*(a-3)/6,a*(a-2)*(a-3)/2,
                     -a*(a-1)*(a-3)/2,a*(a-1)*(a-2)/6]
            def intensity(table):
                result = 0.
                for factor,row in zip(basis,table):
                    value = 0j
                    for c in reversed(row):
                        value = z*value+c
                    result += factor*value.real
                return result
            t = intensity(rows)
            total += weight*t
            if rotate:
                op = intensity(alternatives)
                mix = transport_mix(angle,v)
                readings.append((weight,op-t,mix))
            else:
                diagonal += weight*sum(a*r[0].real for a,r in zip(basis,rows))
    if rotate:
        return monitor_interval(total,readings)
    return total,diagonal


def monitor_interval(base,readings):
    """Each row carries normalized incident mass, conversion gain, cross fraction."""
    observed = sum(w*x for w,_,x in readings)
    transported = base+sum(w*x*g for w,g,x in readings)
    def endpoint(reverse):
        left = observed
        result = base
        for w,g,_ in sorted(readings,key=lambda r:r[1],reverse=reverse):
            take = min(left,w)
            result += take*g
            left -= take
            if left<=0:
                break
        assert left<1e-12
        return result
    low,high = endpoint(False),endpoint(True)
    assert low-1e-11<=transported<=high+1e-11
    return transported,low,high,observed


def line_result(line, depth, waist, refinement):
    wavelength, angle, *_ = line
    k = 2*pi/wavelength
    b = sqrt(1.52**2-sin(radians(angle))**2)
    limit = cos(radians(angle))
    L = k*waist
    cut = min(9., L*limit)
    retained = erf(cut/sqrt(2))
    panels = 3*refinement
    coeff = paths(line, depth, 0., panels)
    # Hold x geometry and both ports at v=0. The round-trip relative
    # phase varies rapidly, but only a few different path lags occur.
    cap = cut/L
    slope = 2*depth*k*cap/(L*sqrt(b*b-cap*cap))
    count = ceil(len(coeff)*cut*slope/6)*refinement+4
    gamma = [0j]*len(coeff)
    for t, w in gauss(0., cut, count):
        v = t/L
        dz = -v*v/(b+sqrt(b*b-v*v))
        step = phasor(2j*depth*k*dz)
        p = w*sqrt(2/pi)*exp(-t*t/2)/retained
        for m in range(len(coeff)):
            gamma[m] += p
            p *= step
    assert abs(gamma[0]-1) < 1e-11 and max(map(abs, gamma)) <= 1+1e-11
    phase_only = sum((a*g).real for a, g in zip(coeff, gamma))
    paraxial = sum((a/(1+2j*m*depth*k/(b*L*L))**.5).real for m, a in enumerate(coeff))

    # Independent sensitivity test without round trips. Restore angular
    # changes in the local coating, rear face and x shift. Use v=limit sin(s)
    # to regularize the normal air wavenumber at the propagation cutoff.
    first = paths(line, depth, 0., panels, True)[0].real
    angular = 0.
    for s, w in gauss(0., asin(min(1., cap/limit)), panels):
        v = limit*sin(s)
        weight = w*L*limit*cos(s)*sqrt(2/pi)*exp(-.5*(v*L)**2)/retained
        angular += weight*paths(line, depth, v, panels, True)[0].real
    return dict(rigid=sum(coeff).real, phase_only=phase_only, paraxial=paraxial,
                retained=retained, first=first, angular_first=angular,
                gamma1=[gamma[1].real, gamma[1].imag])


def evaluate(depth, waist, refinement=1):
    rows = [line_result(line, depth, waist, refinement) for line in LINES]

    def share(key):
        rates = [line[0]*line[-1]*row[key] for line, row in zip(LINES, rows)]
        return rates[0]/sum(rates)

    return rows, {k: share(k) for k in ("rigid", "phase_only", "paraxial")}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refine", action="store_true")
    args = parser.parse_args()
    control = monitor_interval(.4,[(.25,.4,.5),(.75,-.2,.5)])
    assert max(abs(x-y) for x,y in zip(control,(.375,.3,.45,.5)))<1e-12
    for depth, waist, expected in ((500000, 500, .1035350174),
                                   (500100, 500, .1036086374),
                                   (500000, 10000, .1017644349)):
        rows, share = evaluate(depth, waist)
        baseline = .10111176485 if depth == 500000 else .10520009281
        assert abs(share["rigid"]-baseline) < 1e-8
        assert abs(share["phase_only"]-expected) < 1e-7
        assert abs(share["phase_only"]-share["paraxial"]) < 1e-7
        change = rows[0]["angular_first"]-rows[0]["first"]
        if waist == 500:
            assert .027 < change < .029 and .994 < rows[2]["retained"] < .995
        else:
            assert 0 < change < .0001
        print("synthetic depth_nm", depth, "waist_nm", waist, share)
        for line, row in zip(LINES, rows):
            print(line[0], row)
        if waist == 500:
            for panels in (8,16):
                all_paths = [angular_returns(line,depth,waist,panels) for line in LINES]
                rates = [line[0]*line[-1]*r[0] for line,r in zip(LINES,all_paths)]
                ratio = rates[0]/sum(rates)
                assert all(0<t<1 and 0<d<1 for t,d in all_paths)
                assert all(d>=r["angular_first"]-2e-4 for (_,d),r in zip(all_paths,rows))
                print("Angle returns",depth,panels,all_paths,ratio)
                if panels==16:
                    assert max(abs(t-u) for (t,_),(u,_) in zip(all_paths,coarse))<1e-3
                coarse = all_paths
            assert transport_mix(45,0.)==0.
            assert abs(transport_mix(45,.25)-.053747029827811)<1e-13
            assert abs(transport_mix(45,.25)-transport_mix(45,-.25))<1e-14
            for panels in (8,16):
                data = [angular_returns(line,depth,waist,panels,rotate=True)
                        for line in LINES]
                rotated = [r[0] for r in data]
                rates = [line[0]*line[-1]*t for line,t in zip(LINES,rotated)]
                def bound(top):
                    counts = [line[0]*line[-1]*r[2 if (i==0)==top else 1]
                              for i,(line,r) in enumerate(zip(LINES,data))]
                    return counts[0]/sum(counts)
                interval = [bound(False),bound(True)]
                print("Pupil monitor",depth,panels,[r[3] for r in data],interval)
                fraction = rates[0]/sum(rates)
                print("Transported pupil",depth,panels,rotated,fraction)
                if panels==16:
                    assert abs(fraction-prev)<1e-3
                    assert max(abs(a-b) for a,b in zip(interval,last))<1e-3
                    assert abs(fraction-ratio)>1e-6
                prev,last = fraction,interval
            if args.refine:
                resolved = [angular_returns(line,depth,waist,32,2) for line in LINES]
                print("Angle refinement",depth,resolved)
        if args.refine:
            fine, updated = evaluate(depth, waist, 2)
            error = max(abs(a[k]-b[k]) for a, b in zip(rows, fine)
                        for k in ("rigid", "phase_only", "first", "angular_first"))
            assert error < 1e-7 and abs(updated["phase_only"]-share["phase_only"]) < 1e-8
            print("largest absolute transmittance change", error)
