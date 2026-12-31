"""Independent angular integration of the portable complex radiation."""
from math import sqrt,pi
from os_photonics.cubepolar import build, focus_far,read_focus

pupil = dict(source="synthetic",power_W=.001,na=1.4,inner_na=.8,origin_xy_nm=[9,15])
layers=[dict(n=1.25,thickness_nm=110),dict(n=1.45,thickness_nm=40)]
for pupil,extra in [(dict(pupil,radial=16),dict(support_layers=layers,panels=5)),(pupil,{}),(dict(pupil,vortex=1,profile_na=[[.8,0,1],[1,1,0],[1.4,2,-1]]),{})]:
    support = dict(n=1.5,gap_nm=0,feedback_rtol=1e-11,glass_pupil=pupil,**extra)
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

# Constant phase reversal across the aperture preserves self powers
# and negates each balanced reading against the same reference.
from os_photonics import solve
port = dict(na=1.4,inner_na=.8,analyzer=[1,0,0],
            receive=dict(source="synthetic",reference_sqrt_W=[1e-4,2e-5],phase_rad=[0,1]))
def sample(sign):
    profile = [[n,sign*x,sign*y] for n,x,y in pupil["profile_na"]]
    config = dict(support,collection=port,glass_pupil=dict(pupil,profile_na=profile))
    return solve(dict(case,operation="finite",wavelength_nm=532,support=config))["result"]["finite"]["beam"]
a,b = sample(1),sample(-1)
assert abs(a["absorbed_W"]-b["absorbed_W"])<1e-18
assert a["receive"]["status"]==b["receive"]["status"]=="computed"
for x,y in zip(a["receive"]["frames"],b["receive"]["frames"]):
    assert abs(x["balanced_W"]+y["balanced_W"])<1e-18<abs(x["balanced_W"])
