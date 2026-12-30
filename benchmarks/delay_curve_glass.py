"""Airy group delay and its slope against bounded phase jets. #7 8238194961."""
import json
from math import sin, cos, pi
from delay_glass import readings
from os_photonics.delay_curve import solve


def study():
    d = .00075/299792458
    center = 193*10**12
    angle = 4*pi*d*center
    for meta,data in readings():
        r = ((1.5-meta["index"])/(1.5+meta["index"]))**2
        slope = -8*pi*r*d*d*(1-r*r)*sin(angle)/(1+r*r-2*r*cos(angle))**2
        third = 32*pi*pi*d**3*r*(1+r)/(1-r)**3
        for pad in (False,True):
            freq = data["frequency_Hz"]
            radii = [1e-5+(third*abs(f-center)**3/6 if pad else 0) for f in freq]
            report = solve(**dict(data,radius_turns=radii),center_Hz=center,
                           slope_s_per_Hz=[-1e-23,1e-23])
            def covers(branch):
                # Direct intercept test at the two analytic derivatives.
                lower, upper = [], []
                for name,n in zip(report["used_Hz"],branch["turns"]):
                    i = freq.index(int(name))
                    x = freq[i]-center
                    p = data["phase_turns"][i]+n-meta["airy_s"]*x-slope*x*x/2
                    lower.append(p-radii[i])
                    upper.append(p+radii[i])
                return max(lower)<=min(upper)
            yield dict(**meta,pad=pad, slope_s_per_Hz=slope, max_radius=max(radii),
                       covers=any(map(covers,report["branches"])),**report)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row,allow_nan=False))
