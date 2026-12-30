"""Compare interpolation with independent point enclosures, including angular phases."""
from flint import ctx
from os_photonics.radius_field import prepare, project
from os_photonics.radial_enclosure import enclose, _angular_series

args = dict(wavelength_nm=532, core=("1.49946875", ".01"), edge=("1.50046875", ".01"),
            counter=(0, 1))
model = prepare(**args, radius_nm="142.08", half_nm=".02", disk_nm=".25")
out = project(model=model, cosines=[1., 0.], weights=[(1, 0), (0, 1j)])
with ctx.workprec(192):
    assert out["enclosure"].real.rad() < out["direct"].real.rad()
    for r in ("142.06", "142.071", "142.10"):
        ref = enclose(**args, radius_nm=r, irradiance_W_m2=1000, order=10)
        s, t = _angular_series(ref["driven"])
        # cos(j*pi/2) cycles through 1,0,-1,0.
        v = sum(s)+1j*sum(z*(1, 0, -1, 0)[j % 4] for j, z in enumerate(t))
        assert out["enclosure"].contains(v)
        assert out["direct"].contains(v)
try:
    prepare(**args, radius_nm="142.08", half_nm=".02", disk_nm=".02")
except ValueError:
    pass
else:
    raise AssertionError("contour must strictly contain the real interval")
