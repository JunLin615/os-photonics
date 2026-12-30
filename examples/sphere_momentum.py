"""Volume-matched synthetic scatterer compared with Mie momentum in vacuum."""
from itertools import product
from math import pi
from os_photonics import session


def mesh(count,basis):
    center = (count-1)/2
    points = [p for p in product(range(count),repeat=3)
              if sum((x-center)**2 for x in p)<=(count/2)**2]
    pitch = 80*(4*pi/(3*len(points)))**(1/3)
    return dict(task="cubewave",basis=basis,nodes=4,pitch_nm=pitch,
                origin_nm=[-center*pitch]*3,
                cells=[dict(ijk=list(p),n=[1.5,.01]) for p in points])


with session() as run:
    common = dict(wavelength_nm=532.,force_irradiance_W_m2=1000.)
    ref = run([dict(common,task="mie",radius_nm=80.,n=[1.5,.01])])[0]["result"]
    pressure = ref["momentum"]["longitudinal_N"]
    assert abs(pressure/1.14052136433e-20-1)<1e-9
    for basis in ("constant","incident"):
        for count in (2,3,4):
            case = dict(common,**mesh(count,basis))
            out = run([case])[0]["result"]
            assert out["status"]=="computed"
            force = out["momentum"]
            diff = force["longitudinal_N"]/pressure-1
            first = force["scattered_first_nm2"][2]/ref["momentum"]["scattered_first_nm2"]-1
            ext = out["extinction_nm2"]/ref["extinction_nm2"]-1
            print("Sphere momentum",basis,len(case["cells"]),out["diagnostics"]["blocks"],
                  diff,first,ext)
            if count==4:
                assert abs(diff)<.001 and abs(first)>.04
                if basis=="incident":
                    assert out["diagnostics"]["blocks"]==40 and -.047<first<-.046
                else:
                    assert -.144<first<-.142
