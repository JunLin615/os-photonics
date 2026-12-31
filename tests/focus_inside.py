"""Independent Maxwell interface conditions at front, internal and rear faces."""
from os_photonics.cubepolar import build, focus_near

layers=[dict(n=1.23,n_z=1.32,thickness_nm=55),dict(n=1.39,n_z=1.41,thickness_nm=30)]
points=[[9,-7,z] for z in [0,-1e-7,-55+1e-7,-55,-85+1e-7,-85]]
pupil=dict(source="synthetic",na=1.45,inner_na=.3,power_W=.001,radial=16,origin_xy_nm=[5,-3])
support=dict(n=1.5,gap_nm=15,feedback_rtol=1e-11,glass_pupil=pupil,
             support_layers=layers,near_nm=points,panels=5)
case=dict(task="array_patch",source="synthetic",periods=[1,1],indices=[[[1.4,.04]]],
          pixel_nm=30,support=support)
packet=build(case,wavelengths_nm=[532])
rows=focus_near(packet,532,[[.6,0],[0,.8]])["rows"]
assert [r.get("support_layer") for r in rows]==[None,0,0,1,1,None]
for i,(n,m) in enumerate([(1,1.32),(1.32,1.41),(1.41,1.5)]):
    a,b=rows[2*i:2*i+2]
    for key in ("empty","total"):
        for j,(u,v) in enumerate(zip(a[key],b[key])):
            delta=abs(complex(*u)*(n*n if j==2 else 1)-complex(*v)*(m*m if j==2 else 1))
            print(i,key,j,delta)
            assert delta<1e-8
    if i:
        for key in ("ordinary","supercritical","evanescent"):
            for j,(u,v) in enumerate(zip(a[key],b[key])):
                assert abs(complex(*u)*(n*n if j==2 else 1)-complex(*v)*(m*m if j==2 else 1))<1e-9
