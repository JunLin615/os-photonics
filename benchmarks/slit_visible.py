"""Revisit archived scans without using any pole or force observations."""
import json
import sys
from slit_common import groups
from slit_pixel_energy import integrate,profile,np
from slit_uniform import BEAMS
from os_photonics.slit_visible import compare


def inputs(case):
    keys = ("source","wavelength_nm","irradiance_W_m2","readings","pilots","mask_monitor","drive",
            "alpha","matched","stationary","ideal_steps","independent_poisson","field_margin","half_deg")
    return dict(family=case["family"],matched=True,alpha=.05,error=.0001001,
                scans=[{k:raw[k] for k in keys} for raw in case["direct"]])


def coverage(scans,g):
    covered = 0
    z = 1j*BEAMS[1j]
    for row,ratio in zip(scans,[z,-z,.6+.3j,-.4-.6j]):
        angles = row["response"]["angles"]
        j,k = np.indices((len(angles),2))
        _,actual = profile(angles)
        weights = actual[:,None,:]*(1+.002*np.cos(.51*j+.77*k))[:,:,None]*np.exp(
            .003j*np.sin(.87*j+.42*k))[:,:,None]
        y = integrate(angles,weights,.35,142.08,g,ratio,16,24)/(1+8e-6*np.exp(1.1j))
        for i,r in enumerate(row["readings"]):
            for c,key in enumerate(("S1","S2")):
                covered += int(abs(complex(*r[key]["center"])-y[i,c])<=r[key]["radius"])
    return covered


if __name__=="__main__":
    for g,N,batch,case in groups():
        args = inputs(case)
        for gain in (1e-5,.001):
            if "--export" in sys.argv:
                print(json.dumps(dict(args,gain_radius=gain)))
                sys.exit()
            result = compare(**args,gain_radius=gain)
            if gain==1e-5:
                accepted = coverage(result["scans"],g)
            print(g,N,gain,accepted,result["status"],*[v["signed_lower"] for v in result["scores"].values()])
