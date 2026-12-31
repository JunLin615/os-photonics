"""Independent centered curl of E in a transparent support."""
from math import pi
from os_photonics import solve
from os_photonics.cubepolar import build, focus_near, focus_layer_heat

def check(index,layers):
    d = .01
    points = [[7,-9,-55]]
    for i in range(3):
        for sign in (1,-1):
            points.append([x+sign*d*(j==i) for j,x in enumerate(points[0])])
    pupil=dict(source="synthetic",na=.85*index,inner_na=.2,power_W=.001,radial=16)
    support=dict(n=index,gap_nm=15,feedback_rtol=1e-11,glass_pupil=pupil,
                 support_layers=layers,near_nm=points,panels=5)
    case=dict(task="array_patch",source="synthetic",periods=[1,1],indices=[[[1.4,.04]]],
              pixel_nm=30,support=support)
    jones=[[.6,0],[0,.8]]
    rows=solve(dict(case,operation="finite",wavelength_nm=532,
                    support=dict(support,polarization=jones)))["result"]["finite"]["near"]["rows"]
    for key in ("empty","total","transmitted"):
        def diff(i,j):
            return (complex(*rows[1+2*i][key][j])-complex(*rows[2+2*i][key][j]))/(2*d)
        h = rows[0][("scattered" if key=="transmitted" else key)+"_h"]
        for z,(i,j) in zip(h,((1,2),(2,0),(0,1))):
            curl = (diff(i,j)-diff(j,i))*532/(2j*pi)
            print(key,abs(complex(*z)-curl))
            assert abs(complex(*z)-curl)<1e-7
    support["near_nm"]=points[:1]
    packet=build(case,wavelengths_nm=[532])
    row=focus_near(packet,532,jones)["rows"][0]
    assert row["poynting_W_m2"][2]>0
    heat=focus_layer_heat(packet,532,jones,[[1e-5,2e-5]]*len(layers),[[10,12,15]],"synthetic")
    # Ohmic loss from peak electric phasors in SI.
    impedance=376.730313668
    peak2=2*impedance*pupil["power_W"]/(532e-9/index)**2
    sigma=2*pi*299792458/532e-9*8.8541878128e-12*1e-5
    e2=sum(abs(complex(*z))**2*w for z,w in zip(row["total"],[1,1,2]))
    expected=peak2*sigma*e2/2*10*12*15*1e-27
    assert abs(heat["total_W"]/expected-1)<1e-8
    print("heat W",heat["total_W"])
    for a,b in zip(row["total_h"],rows[0]["total_h"]):
        assert abs(complex(*a)-complex(*b))<1e-12

check(1,[dict(n=1.6,thickness_nm=300)])
check(1.5,[dict(n=1.24,n_z=1.29,thickness_nm=110),dict(n=1.42,thickness_nm=30)])
