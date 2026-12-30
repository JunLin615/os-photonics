"""Volume-matched synthetic scatterer compared with Mie momentum in vacuum."""
from itertools import product
from math import pi
from os_photonics import session


def mesh(count,basis,radius=80):
    center = (count-1)/2
    points = [p for p in product(range(count),repeat=3)
              if sum((x-center)**2 for x in p)<=(count/2)**2]
    pitch = radius*(4*pi/(3*len(points)))**(1/3)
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

    # Sphere symmetry forbids net lateral force here. The stair-step
    # model has only threefold symmetry around this direction.
    from math import sqrt
    axis = [v/sqrt(3) for v in (1,-1,1)]
    p = [v/sqrt(2) for v in (1,1,0)]
    s = [v/sqrt(6) for v in (1,-1,-2)]
    def transverse(count,pol):
        case = dict(common,**mesh(count,"incident"),direction=axis,polarization=pol)
        out = run([case])[0]["result"]
        assert out["status"]=="computed"
        lateral = sum(x*y for x,y in zip(out["momentum"]["force_N"],s))/pressure
        print("Body diagonal",count,out["diagnostics"]["blocks"],lateral)
        return lateral
    values = [transverse(n,p) for n in (2,3,4)]
    assert values[0]>values[1]>0>values[2]
    assert abs(values[2]+.001540434)<1e-7
    assert abs(values[2]+transverse(4,s))<1e-10

    # Keep the same fields and compare force sign as size increases.
    beams = dict(common,counter=dict(amplitude=[0.,1.]))
    for radius in (80,150):
        query = dict(beams,task="mie",radius_nm=radius,n=[1.5,.01])
        exact,more = [r["result"]["standing"] for r in run([query,dict(query,max_order=14)])]
        target = exact["longitudinal_N"]
        assert abs(target/more["longitudinal_N"]-1)<1e-8
        assert (target>0)==(radius==80)
        for count in (3,4):
            case = dict(beams,**mesh(count,"constant",radius))
            approx = run([case])[0]["result"]
            assert approx["status"]=="computed"
            actual = approx["momentum"]["longitudinal_N"]
            if radius==80:
                assert abs(actual/target-1)<.03
            elif count==4:
                assert actual>0>target
            print("Standing sphere",radius,count,target,actual,
                  approx["absorption_nm2"]/exact["absorption_nm2"]-1)
