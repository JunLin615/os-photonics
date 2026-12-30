"""Cross-check a radial-prior tail with the shell solver and raw monitor."""
from os_photonics.slit_tail import bound
from os_photonics.slit_pole_ports import solve
from os_photonics.utilities import guide


prior = dict(source="synthetic",radius_max_nm=142.08,real_min=1.4,imag_max=.1,abs_max=1.6)
q = dict(prior,wavelength_nm=532,counter=[0,1])
# Node radialSphere.cjs constant n=1.5+.01i, counter=i, R=142.08 nm.
for order,expected in zip((4,6,8,10,12),(.019478300974705303,1.8122774712526046e-6,
        1.6144963217414333e-10,6.926212104369671e-15,1.5202990468314622e-19)):
    A = bound(**q,order=order)["amplitude"]
    assert expected<A<expected*1.00001
    assert bound(**q,order=order,counter_radius=.02)["amplitude"]>=1.009999*A
assert bound(**dict(q,order=8,imag_max=1.5))["reason"]=="interior_energy"
assert bound(**dict(q,order=8,counter=[.3,.4]))["counter_abs_max"]>=.5
assert bound(**dict(q,order=64,radius_max_nm=.01))["amplitude"]>0
for bad in (dict(radius_max_nm=0),dict(counter_radius=-1),dict(abs_max=1)):
    try:
        bound(**dict(q,order=8,**bad))
    except ValueError:
        continue
    raise AssertionError("invalid envelope")

scan = guide("slit_pole_ports")["example"]
del scan["amplitude_tail"]
out = solve(**scan,radial_envelope=dict(prior,radius_max_nm=145))
lo,hi = out["force"]["conditional_N"]
assert lo<=2.9506239991809035e-22<=hi
assert solve(**scan,radial_envelope=dict(prior,radius_max_nm=300))["status"]=="unresolved"
