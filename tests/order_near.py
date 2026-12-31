"""Independent spatial DFT and flux closure of exterior near-field tables."""
from cmath import exp
from math import pi, sqrt, cos, radians
from tempfile import NamedTemporaryFile
import json
import sys
import subprocess
from os_photonics import order_bank, order_near
from os_photonics.utilities import guide

job = guide("order_bank")["example"]
drive = [[3,0],[0,4]]
for angle in (0,19):
    job["nodes"][0]["angle_deg"] = angle
    bank = order_bank.solve(**job,exterior_fields=True)
    node = bank["nodes"][0]
    for side in ("R","T"):
        samples = [[i*500/7,j*435/7,d] for d in (5,105) for i in range(7) for j in range(7)]
        args = dict(wavelength_nm=600,angle_deg=angle,azimuth_deg=31,side=side,ps_V_m=drive,
                    points_nm=samples,tolerance_V_m=0,tolerance_A_m=0)
        report = order_near.read(bank,**args)
        assert report["status"]=="unresolved"
        assert order_near.read(bank,**dict(args,angle_deg=7))["status"]=="missing"
        with NamedTemporaryFile("w") as f:
            json.dump(bank,f)
            f.flush()
            assert report==json.loads(subprocess.check_output(
                [sys.executable,"-I","-S",order_near.__file__,f.name],input=json.dumps(args),text=True))
        power = sum(abs(sum(complex(*a)*complex(*b) for a,b in zip(r,drive)))**2
                    for o in node["orders"] if o["side"]==side for r in o["jones"])
        expected = (1 if side=="T" else -1)*power*cos(radians(angle))/(2*376.730313)
        values = report["samples"]
        for plane in (values[:49],values[49:]):
            assert abs(sum(p["flux_z_W_m2"] for p in plane)/49-expected)<1e-14
        if angle==0:
            def amplitude(plane):
                return sum(complex(*p["E_V_m"][0])*exp(-2j*pi*p["point_nm"][0]/500)
                           for p in plane)/49
            near,far = amplitude(values[:49]),amplitude(values[49:])
            decay = exp(-2*pi*100*sqrt(1/500**2-1/600**2))
            assert abs(near)>1e-5 and abs(far/near-decay)<1e-12
            print(side,abs(near),abs(far),decay.real,expected)
