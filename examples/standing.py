"""Synthetic absorbing micro-particle with two equal plane waves."""
from math import sqrt
from os_photonics import session
from os_photonics.standing import bounds


if __name__=="__main__":
    with session() as run:
        device = dict(task="cubewave",pitch_nm=4,wavelength_nm=640,
                      cells=[dict(ijk=[0,0,0],n=[1.6,.04])],
                      force_irradiance_W_m2=1000.)
        case = dict(source="synthetic standing wave",device=device,ratio=1.,
                    run=run,axis=[0,0,1])
        baseline = bounds(**case)
        a = baseline["absorption_W"][0]
        peak = baseline["maximum"]["force_N"]
        assert abs(peak/4.305738295e-24-1)<1e-8
        assert abs(a/6.962682313e-17-1)<1e-8
        equal = bounds(**case,heat_interval_W=[a,a])
        tight = bounds(**case,heat_interval_W=[1.8*a,1.9*a])
        assert bounds(**case,heat_interval_W=[3*a,4*a])["status"]=="incompatible"
        assert bounds(**case,visibility=.5,heat_interval_W=[1.8*a,1.9*a])["status"]=="incompatible"
        for row,factor in [(equal,1.),(tight,.6)]:
            for key,sign in (("minimum",-1),("maximum",1)):
                witness = row[key]
                assert abs(witness["force_N"]/peak-sign*factor)<1e-9
                direct = run([dict(device,counter=dict(amplitude=witness["coherence"]))])[0]["result"]
                assert direct["status"]=="computed"
                assert abs(direct["momentum"]["force_N"][2]-witness["force_N"])<1e-32
                assert abs(direct["absorption_nm2"]*1e-15-witness["absorbed_W"])<1e-25
            print("Standing force",row["heat_interval_W"],row["range_N"])
        # Half visibility attained by two equally weighted deterministic phases.
        partial = bounds(**case,visibility=.5)
        phases = [[sign*sqrt(.75),.5] for sign in (-1,1)]
        rows = run([dict(device,counter=dict(amplitude=z)) for z in phases])
        mean = sum(r["result"]["momentum"]["force_N"][2] for r in rows)/2
        assert abs(partial["maximum"]["force_N"]-mean)<1e-32
