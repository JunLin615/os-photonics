"""Compare grid, window and internal iteration errors separately."""
from cmath import exp
from math import pi, sqrt

from os_photonics import session
from os_photonics.strip_diffraction import diffract, _hop, receive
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


if __name__=="__main__":
    direct_check()
    with session() as run:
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

        # Four independent beam inputs, with the 650 nm line split equally.
        stack = []
        for n in (2.15,1.45)*8:
            material = dict(source="synthetic",samples=[[450,n+.01,0],[550,n,0],[900,n-.02,0]])
            stack.append(dict(n=material,thickness_nm=510/4/sqrt(n*n-.5)))
        rays = [dict(wavelength_nm=w,polarization=p,angle_deg=a,center_nm=x*700000,
                     power_W=weight*.001/3,waist_nm=300000,qe=qe)
                for w,a,p,x,weight,qe in [(532,50,"p",-1,1,.8),(650,40,"s",-1,.5,.4),
                                          (650,40,"s",1,.5,.4),(800,45,"p",1,1,.2)]]
        for cells,padding in [(128,2),(256,2),(256,4),(512,4)]:
            plate = dict(source="synthetic D510",layers=stack,thickness_nm=500000,
                         substrate_n=1.52,slope_per_mm=.01,edge_nm=[-1e6,1e6],
                         cells=cells,padding=padding,returns=6)
            out = receive(plate=plate,rays=rays,target_nm=532,detector_source="synthetic",run=run)
            line = out["primary_share"]["range"]
            t = [row["response"]["T"] for row in out["rows"]]
            scaled = [t[0]*532*.8,(t[1]+t[2])*650*.2,t[3]*800*.2]
            assert line[0]-1e-14<=scaled[0]/sum(scaled)<=line[1]+1e-14
            print("Diffracted electrons",cells,padding,line,t)

        # A missing response cannot be silently assigned zero.
        unknown = dict(rays[0])
        del unknown["qe"]
        gap = receive(plate=dict(plate,cells=32,padding=2),rays=[unknown],target_nm=532,
                      detector_source="synthetic gap",run=run)
        assert gap["uncalibrated_W"]==gap["transmitted_W"]
        assert gap["primary_e_s"][0]==0 and gap["primary_share"]["status"]=="unresolved"

        # The true uncut input is one, but the midpoint Gaussian peak
        # alone can exceed that power on a coarse mesh.
        from math import erf
        tiny = dict(case,center_nm=125000.,waist_nm=20000.,cells=8,padding=2,layers=[])
        bad = diffract(**tiny,run=run)
        projected = diffract(**tiny,run=run,sampling="cell")
        exact_cell = sqrt(2*pi)*.08*erf(6.25)**2
        assert bad["sampled_incident"]>9
        assert abs(projected["sampled_incident"]-exact_cell)<1e-12
        assert abs(projected["projection_loss"]+exact_cell-1)<1e-12
        assert bad["input_l2_error"]>projected["input_l2_error"]>.8
        print("Narrow input",bad["sampled_incident"],projected["sampled_incident"],
              projected["projection_loss"])
        for n in (128,256,512):
            avg = diffract(**case,cells=n,padding=4,run=run,sampling="cell")
            assert abs(avg["sampled_incident"]+avg["missed"]+avg["projection_loss"]-1)<1e-12
            print("Projected right",n,avg["T"],avg["input_l2_error"])
