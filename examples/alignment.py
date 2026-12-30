"""Synthetic axial alignment torque. No measured materials or devices."""
from math import sqrt

from os_photonics import session


def tilted(sign, pitch):
    h = sqrt(.5)
    axes = [[h,sign*h,0],[-sign*h,h,0],[0,0,1]]
    material = dict(source="synthetic rotated dielectric", wavelength_nm=532,
                    axes=axes, indices=[2.,1.5,1.5])
    return dict(task="cubewave", wavelength_nm=532, pitch_nm=pitch,
                force_irradiance_W_m2=1000., axial_torque=True,
                cells=[dict(ijk=[0,0,0], principal=material)])


def main():
    with session() as run:
        for pitch in (20,10,2):
            # Uniform polarization, isotropic 1/3 volume-averaged self term.
            delta = 3*((4-1)/(4+2)-(2.25-1)/(2.25+2))
            scale = (1000/299792458)*(pitch*1e-9)**3*delta/2
            rows = run([tilted(s,pitch) for s in (1,-1)])
            torques = []
            for sign,row in zip((1,-1),rows):
                r = row["result"]
                assert r["status"]=="computed" and r["absorption_nm2"]==0
                a = r["momentum"]["axial_torque"]
                torques.append(a["torque_N_m"])
                assert abs(torques[-1]/(-sign*scale)-1)<2.2e-5*pitch**2
            assert abs(sum(torques))<1e-11*scale
            print("Alignment",pitch,"nm",*torques,"N m",torques[1]/scale-1)

        # Translate a dissimilar pair in y. Check the signed change
        # using linear momentum, independent of the angular expansion.
        pair = dict(tilted(1,55),polarization=[[1,0],[0,1],0],
                    cells=[dict(ijk=[0,0,0],n=1.5),dict(ijk=[1,0,0],n=[2,.05])])
        base = run([dict(pair,polar_nodes=16)])[0]["result"]
        assert base["status"]=="computed"
        m = base["momentum"]
        expected = m["axial_torque"]["torque_N_m"]-320e-9*m["force_N"][0]
        for n in (6,8,12,16):
            r = run([dict(pair,origin_nm=[0,320,0],polar_nodes=n)])[0]["result"]
            a = r["momentum"]["axial_torque"]
            assert r["status"]==("computed" if n>=12 else "unresolved")
            if n>=12:
                assert abs(a["torque_N_m"]/expected-1)<1e-10
            print("Lever",n,r["status"],a["torque_N_m"],a["angular_indicator_N_m"],"N m")


if __name__=="__main__":
    main()
