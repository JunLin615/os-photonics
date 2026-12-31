"""Independent angular integration of the portable complex radiation."""
from math import sqrt,pi
from os_photonics.cubepolar import build, focus_far,read_focus

pupil = dict(source="synthetic",power_W=.001,na=1.4,inner_na=.8,origin_xy_nm=[9,15])
support = dict(n=1.5,gap_nm=0,feedback_rtol=1e-11,glass_pupil=pupil)
case = dict(task="array_patch",source="synthetic",periods=[2,1],indices=[[[1.4,.04]]],pixel_nm=30,
            support=support,export_models=True)
packet = build(case,wavelengths_nm=[532])
jones = [[.6,0],[0,.8]]
reference = read_focus(packet,[dict(weight=1,wavelength_nm=532,ensemble=[[1,*jones]])])["rows"][0]
for side,n,key in [("upper",1,"transmitted"),("substrate",1.5,"reflected")]:
    stops = [0,.8,1] if n==1 else [0,.8,1,1.4,1.5]
    weights,directions=[],[]
    for lo,hi in zip(stops,stops[1:]):
        u,v = sqrt(1-(hi/n)**2),sqrt(1-(lo/n)**2)
        # Simpson quadrature clustered at both ends around the host light line.
        for i in range(1,80):
            t=i/80
            mu=u+(v-u)*t*t*(3-2*t)
            for j in range(12):
                weights.append(2*pi/12*(v-u)*6*t*(1-t)*(4 if i%2 else 2)/240)
                directions.append(dict(side=side,na=n*sqrt(1-mu**2),azimuth_deg=j*30))
    radiation = focus_far(packet,532,jones,directions)
    for field,suffix in [("total_W_sr","_W"),("interference_W_sr","_cross_W")]:
        value = sum(w*r[field] for w,r in zip(weights,radiation["rows"]))
        expected = reference[key+suffix]
        print(key,field,value,expected)
        assert abs(value-expected)<1e-6*abs(expected)
