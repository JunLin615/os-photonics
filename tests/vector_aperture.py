from cmath import exp
from math import hypot, tau
from os_photonics.finite_aperture import solve

# Constant x field on a disk. Integrate the transverse second derivative of
# the Green function using its boundary derivative around the circumference.
a, z, k = 1000, 1500, tau/500
r = hypot(a, z)
e = exp(1j*k*z)-z/r*exp(1j*k*r)
h = (k*k*(exp(1j*k*r)-exp(1j*k*z))/(1j*k)
     +a*a*exp(1j*k*r)*(1j*k*r-1)/(2*r**3))/(1j*k)
disk = [[[int(i*i+j*j <= 100**2), 0] for i in range(-100, 101)] for j in range(-100, 101)]
zero = [[[0,0]]*201]*201
plane = dict(ex=disk, ey=zero, dx_nm=10, dy_nm=10, wavelength_nm=750, n=1.5, field_unit_v_m=2)
case = dict(source="synthetic disk", origin_nm=[-1000,-1000], target_origin_nm=[0,0],
            shape=[1,1], dx_nm=100, dy_nm=100, gap_nm=z)
for key, axis, sign in [("ex", "y", 1), ("ey", "x", -1)]:
    out = solve(**case, plane=plane)
    assert abs(complex(*out["plane"][key][0][0])/2-e) < .002
    assert abs(complex(*out["H_A_m"][axis][0][0])*376.730313/3-sign*h) < .002
    assert abs(complex(*out["ez_V_m"][0][0])) < 1e-12
    assert abs(out["flux_z_W_m2"][0][0]*376.730313/3-(e*h.conjugate()).real) < .005
    plane["ex"], plane["ey"] = plane["ey"], plane["ex"]
