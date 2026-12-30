"""Compare grid, window and internal iteration errors separately."""
from cmath import exp
from math import pi, sqrt

from os_photonics import session
from os_photonics.strip_diffraction import diffract, _hop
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
