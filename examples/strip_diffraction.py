"""Compare grid, window and internal iteration errors separately."""
from cmath import exp
from math import pi, sqrt

from os_photonics import session
from os_photonics.strip_diffraction import diffract, _hop, _rect_hop, heat_grid, heat_rectangle, receive
from os_photonics.strip_return import propagate


def direct_check():
    # Direct Fourier sums, including a nonzero carrier and clipped output.
    m = 16
    f = [complex(i%3,2-i%5) for i in range(8)]
    actual = _hop(8,2,750.,.55,1.52,4250.,650.)(f)
    modes = []
    for i in range(m):
        u = .55+(i if i<8 else i-m)*650/(m*750)
        value = sum(x*exp(-2j*pi*j*i/m) for j,x in enumerate(f))
        modes.append(value*exp(2j*pi*4250/650*sqrt(1.52**2-u**2)))
    for j,v in enumerate(actual):
        independent = sum(x*exp(2j*pi*i*j/m) for i,x in enumerate(modes))/m
        assert abs(v-independent)<1e-11


def rectangle(run):
    # Direct finite Fourier series of an off-centre impulse, unequal pitches.
    impulse = [0j]*128
    impulse[3*16+4] = 1.
    out = _rect_hop(16,8,2,690.,410.,.45,1.52,8400.,532.)(impulse)
    for x,y in [(0,7),(4,3),(14,1)]:
        direct = 0j
        for j in range(-8,8):
            for i in range(-16,16):
                u,v = .45+i*532/(32*690),j*532/(16*410)
                cycles = i*(x-4)/32+j*(y-3)/16+8400/532*sqrt(1.52**2-u*u-v*v)
                direct += exp(2j*pi*cycles)/512
        assert abs(out[16*y+x]-direct)<2e-13

    plate = dict(source="synthetic finite glass",layers=[],angle_deg=0.,
                 polarization="s",substrate_n=1.52,wavelength_nm=532.,
                 thickness_nm=18000.,sampling="cell",returns=7)
    ax = dict(edge_nm=[-8000.,8000.],cells=32,waist_nm=3000.,center_nm=0.)
    ay = dict(edge_nm=[-4000.,4000.],cells=16,waist_nm=1600.,center_nm=4000.)
    def model(x,y):
        return diffract(**plate,**x,y_aperture=y,run=run)
    rim,swap = model(ax,ay),model(ay,ax)
    center = model(ax,dict(ay,center_nm=0.))
    for key in ("T","R","missed","mask_loss","sampled_incident"):
        assert abs(rim[key]-swap[key])<1e-12
    assert abs(rim["missed"]-.5)<1e-7
    assert rim["T"]<.5<center["T"] and rim["mask_loss"]>.01
    for r in (rim,center):
        assert abs(r["balance_error"])<1e-9
        assert abs(1-r["missed"]-r["sampled_incident"]-r["projection_loss"])<1e-12
    print("Rectangular transmission",center["T"],rim["T"],rim["mask_loss"],rim["missed"])


if __name__=="__main__":
    direct_check()
    with session() as run:
        rectangle(run)
        layers = [dict(n=n-.02*100/350,thickness_nm=510/4/sqrt(n*n-.5))
                  for n in (2.15,1.45)*8]
        case = dict(source="synthetic D510 right spot",layers=layers,
                    wavelength_nm=650.,angle_deg=40.,polarization="s",substrate_n=1.52,
                    thickness_nm=500000.,waist_nm=300000.,center_nm=700000.,
                    slope_per_mm=.01,edge_nm=[-1e6,1e6])
        rigid = propagate(**case,run=run,panels=4)
        print("Rigid right",rigid)
        results = []
        for cells,padding,returns in [(128,2,8),(256,2,8),(256,4,8),(512,4,8),(512,4,2)]:
            r = diffract(**case,run=run,cells=cells,padding=padding,returns=returns)
            results.append(r)
            print("Diffractive strip",r)
            assert r["mask_loss"]>=-1e-12
            if returns==8:
                assert abs(r["balance_error"])<1e-6
        long,short = results[-2:]
        for port in ("T","R"):
            key = "iteration_error_"+port
            assert abs(long[port]-short[port])<=short[key]+long[key]+1e-12

        # Whole-stack field absorption includes interference with the rear.
        coat = [dict(n=[2.05,.09],thickness_nm=96.),dict(n=[1.45,.05],thickness_nm=185.)]
        flat = dict(source="synthetic absorbing plate",layers=coat,substrate_n=1.52,
                    thickness_nm=2500.,wavelength_nm=532.,angle_deg=0.,polarization="s",
                    center_nm=0.,waist_nm=210000.,edge_nm=[-1e6,1e6],cells=64,
                    layer_absorption=True,returns=12)
        ref = run([dict(task="film",layers=coat+[dict(n=1.52,thickness_nm=2500.)],
                        substrate_n=1.,wavelength_nm=532.,angle_deg=0.,polarization="s")])[0]["result"]
        broad = diffract(**flat,run=run)
        assert abs(broad["balance_error"])<1e-10
        assert abs(ref["A"]-.32641611597)<1e-9
        assert all(abs(row["A"]-v)<2e-6 for row,v in
                   zip(ref["fields"][:2],broad["absorption_by_layer"]))
        clipped = dict(flat,angle_deg=45.,thickness_nm=500000.,center_nm=700000.,
                       slope_per_mm=.01,polarization="p")
        brief,full = [diffract(**dict(clipped,returns=k),run=run) for k in (0,12)]
        def values(r):
            return [v for pair in r["spatial"]["cell_layer_fractions"] for v in pair]
        drift = sum(abs(x-y) for x,y in zip(values(brief),values(full)))
        assert drift<=brief["iteration_error_A_l1"]+full["iteration_error_A_l1"]+1e-13
        assert full["mask_loss"]>.1 and full["A"]>.1
        assert abs(full["balance_error"])<1e-10
        print("Coherent strip heat",broad["absorption_by_layer"],full["A"],
              full["mask_loss"],drift,brief["iteration_error_A_l1"])

        # Mirror the incident spot in y. The x coating gradient stays fixed.
        rect = dict(clipped,cells=32,returns=8,sampling="cell")
        pair = [diffract(**rect,run=run,y_aperture=dict(edge_nm=[-3e5,3e5],
                cells=16,center_nm=c,waist_nm=1.4e5)) for c in (-2e5,2e5)]
        first,last = pair
        assert abs(first["A"]-last["A"])<1e-11
        for r in pair:
            assert abs(r["balance_error"])<1e-9
            try:
                heat_grid(r,incident_W=.001,cells=13)
            except ValueError:
                pass
            else:
                raise AssertionError("flattened rectangle accepted by x-only transfer")
            grid = heat_rectangle(r,incident_W=.001,cells_x=13,cells_y=9)
            assert abs(grid["balance_error_W"])<1e-16
            assert all(abs(change)<=limit for change,limit in
                       zip(grid["moment_change_W_m"],grid["moment_allowance_W_m"]))
            for a,col in zip(r["absorption_by_layer"],zip(*grid["cell_layer_W"])):
                assert abs(a*.001-sum(col))<1e-16
            # Independent centroid from target watts and known aperture.
            cy = sum(p*((i//13+.5)*6e5/9-3e5)
                     for i,p in enumerate(grid["cell_W"]))/grid["total_W"]
            assert cy*(-1 if r is first else 1)>1e5
            print("Rectangular heat",grid["total_W"],cy,grid["moment_change_W_m"])

        # Equal uncut watts at three wavelengths. Move only the pump in y.
        stack = [dict(n=dict(source="synthetic D510",samples=[
                     [500,n+.005,0],[550,n,0],[900,n-.02,0]]),
                      thickness_nm=510/4/sqrt(n*n-.5)) for n in (2.15,1.45)*8]
        plate = dict(source="synthetic D510",layers=stack,substrate_n=1.52,
                     edge_nm=[-1e6,1e6],thickness_nm=500000.,slope_per_mm=.01,
                     y_aperture=dict(edge_nm=[-300000.,300000.],cells=16,
                                     waist_nm=140000.,center_nm=0.),
                     cells=32,returns=6,sampling="cell")
        rays = [dict(wavelength_nm=w,angle_deg=a,polarization=p,center_nm=c,
                     waist_nm=300000.,power_W=power,qe=qe)
                for w,a,p,c,power,qe in [(532,50,"p",-700000,1e-3,.8),
                    (650,40,"s",-700000,.5e-3,.4),(650,40,"s",700000,.5e-3,.4),
                    (800,45,"p",700000,1e-3,.2)]]
        for nx,ny,pad in [(32,16,2),(64,16,2),(32,32,2),(32,16,4)]:
            geometry = dict(plate,cells=nx,padding=pad,
                            y_aperture=dict(plate["y_aperture"],cells=ny))
            for offset in (0.,300000.):
                report = receive(plate=geometry,run=run,target_nm=532,
                                 detector_source="synthetic QE",
                                 rays=[dict(rays[0],center_y_nm=offset)]+rays[1:])
                lo,hi = report["primary_share"]["range"]
                weights = [r["power_W"]*r["qe"]*r["wavelength_nm"]*row["response"]["T"]
                           for r,row in zip(rays,report["rows"])]
                assert lo<=weights[0]/sum(weights)<=hi
                assert (hi<.08 if offset else lo>.08)
                assert geometry["y_aperture"]["center_nm"]==0.
                print("D510 rectangle",nx,ny,pad,offset,lo,hi,
                      report["rows"][0]["response"]["missed"])

        from os_photonics.strip_diffraction import _translated
        # cos(alpha)=.8, sin(alpha)=.6. The upper bound is attained
        # by a two-coordinate power projection at amplitude .6.
        from math import log
        low,high = _translated([.36,.36],sqrt(-2*log(.8)))
        assert low<1e-25 and abs(high-.96**2)<1e-14
        assert _translated([0.,1.],100.)==[0.,1.]
        for radius in (100.,14000.):
            result = receive(plate=plate,run=run,target_nm=532,
                             detector_source="synthetic QE",
                             rays=[dict(rays[0],center_y_nm=300000.,
                                        center_y_radius_nm=radius)]+rays[1:])
            lo,hi = result["primary_share"]["range"]
            assert (hi<.08 if radius==100 else lo<.08<hi)
            print("D510 y uncertainty",radius,lo,hi)

        refined = receive(plate=plate,run=run,target_nm=532,detector_source="synthetic QE",
                          rays=[dict(rays[0],center_y_nm=300000.,center_y_radius_nm=14000.,
                                     registration_panels=2)]+rays[1:])
        a,b = refined["primary_share"]["range"]
        assert lo<=a<=b<=hi and b<.08
        registration = refined["rows"][0]["registration"]
        assert abs(registration["amplitude_remainder"]-sqrt(3)*.01/8)<1e-12
        for shift in (-7000.,7000.):
            pump = dict(rays[0],center_y_nm=300000.+shift)
            pump.pop("qe")
            watts = pump.pop("power_W")
            field = diffract(**dict(plate,y_aperture=dict(plate["y_aperture"],
                             center_nm=pump.pop("center_y_nm"))),**pump,run=run)
            lower,upper = refined["rows"][0]["transmitted_W"]
            assert lower<=watts*field["T"]<=upper
        print("D510 interpolated registration",a,b,registration)

        # All nominal beams at the same y rim. The two opposite translations
        # below can occur together only if registration varies by wavelength.
        import json
        from pathlib import Path
        import subprocess
        import sys
        fixture = Path(__file__).with_name("d510_registration.json").read_text()
        same = json.loads(subprocess.check_output(
            [sys.executable,"-I","-m","os_photonics.strip_diffraction"],
            input=fixture,text=True))
        shared = same["common_y_shift"]["primary_share"]["range"]
        independent = same["primary_share"]["range"]
        def combination(pump,other):
            values = []
            for i,row in enumerate(same["rows"]):
                ray = row["ray"]
                t = row["registration"]["samples"][other if i else pump]["T"]
                values.append(t*ray["power_W"]*ray["wavelength_nm"]*ray["qe"])
            return values[0]/sum(values)
        assert all(shared[0]<=combination(i,i)<=shared[1] for i in range(7))
        assert independent[0]<=combination(6,0)<.08<shared[0]
        assert shared[1]<combination(0,6)<=independent[1]
        print("D510 common registration",shared,independent,combination(6,0),combination(0,6))
