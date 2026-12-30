"""Zero slope and zero phase tilt reduce to a fixed profile in the band."""
from flint import arb, ctx
from os_photonics.line_band import averages, _moments
from os_photonics.radial_band import force_band

setup = dict(radius_nm=100, wavelength_nm=532, core=["1.5", ".01"],
             edge=["1.49", ".01"], irradiance_W_m2=1000,
             count=6, order=7, degree=48, steps=16, disk_nm=".1", centroid_half_nm=0)
args = dict(setup, core_per_nm=[0, 0], edge_per_nm=[0, 0], offset_rad=0,
            slopes_rad_nm=[0, 2, -2], half_nm=".001")
zero, pos, neg = averages(**args)
ref = force_band(**setup, radius_half_nm=0, wavelength_half_nm=".001", counter=[0, 1])
assert zero["centroid_N"].overlaps(ref["centered_N"])
assert pos["centroid_N"].overlaps(neg["centroid_N"])
assert zero["centroid_N"].rad() < zero["support_N"].rad()
for bad in (dict(disk_nm=".0001"), dict(core_per_nm=[0, 20]), dict(slopes_rad_nm=[])):
    try:
        averages(**dict(args, **bad))
    except ValueError:
        continue
    raise AssertionError(bad)

# Enumerate endpoint mixtures and an asymmetric interior atom.
with ctx.workprec(224):
    coeff = list(map(arb, (1, -2, 3, -1, 1)))
    for i in range(-8, 9):
        x = arb(i)/8
        for j in range(5):
            p = arb(j)/4
            bound = _moments(coeff, abs(p*x), p*x*x, arb(0))
            value = 1-2*p*x+3*(2*p*x*x-1)-p*(4*x**3-3*x)+1+p*(8*x**4-8*x*x)
            assert bound.contains(value)
