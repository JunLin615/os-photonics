"""Synthetic post-inversion calibration with independent phase counts."""
import json
import sys
from slit_common import groups
from slit_pair_force import np
from os_photonics.slit_registration import solve,_scaled
from os_photonics.slit_pole_ports import solve as read


def challenge(export):
    rng = np.random.default_rng(771335)
    gain = complex((1+.00045)*np.exp(.00053j))
    def frame(y,N):
        counts = [[int(rng.poisson(N*abs(y+s*r)**2/2+d)) for s,d in ((1,40),(-1,70))]
                  for r in (1,1j,-1,-1j)]
        return dict(reference=1,events_per_unit=N,counts=counts,saturated=False)
    for g,N,batch,case in groups():
        scans = []
        for raw in case["direct"]:
            out = read(**raw)
            poles = out["force"]["point_disks"]
            scans.append(dict(source="synthetic extracted S1",alpha=raw["alpha"],
                              wavelength_nm=532,irradiance_W_m2=1000,drive=out["drive"],
                              **{k:_scaled(v,1/gain) for k,v in poles.items()}))
        def report(monitor,actual,scale):
            args = dict(family=case["family"],scans=scans,alpha=.05,matched=True,
                        pole_error=case["pole_error"],monitor=monitor)
            if export:
                print(json.dumps(args))
                return
            out = solve(**args)
            disk = out["monitor"]
            covered = abs(complex(*disk["center"])-actual)<=disk["radius"]
            print(g,N,scale,covered,disk["radius"],out["status"],out["with_projection"]["signed_lower"])
        anchor = .87*np.exp(-.15j)
        for scale in (1e8,1e10,1e12):
            monitor = dict(forward=frame(anchor,scale),reverse=frame(anchor*gain,scale),
                           matched=True,source="synthetic reference",transfer=1e-5,
                           stationary=True,ideal_steps=True,independent_poisson=True,alpha=.01)
            report(monitor,gain,scale)
            if export:
                return
        # Invalid control uses a matched blank instead of observing the transfer.
        report(dict(monitor,reverse=monitor["forward"]),gain,"invalid")


if __name__=="__main__":
    challenge("--export" in sys.argv)
