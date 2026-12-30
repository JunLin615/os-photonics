"""Boundary limits and exact recovery of the interior stencil."""
import numpy as np
from os_photonics.cooling_cells import deposit, folded

for z in (0., .3, 1.):
    case = dict(points_m=[[.3, .4, z]], power_W=[1.], length_m=1., cells=16)
    row = folded(**case)
    boxes = row["equivalent"]
    assert np.min(boxes["power_W"]) >= 0
    assert abs(sum(boxes["power_W"])-int(z>0)) < 1e-14
    assert row["cancelled_W"] == [float(z==0)]
    if z == .3:
        reference = deposit(**case, method="cubic")
        for key in boxes:
            np.testing.assert_allclose(boxes[key], reference[key])
with np.testing.assert_raises(ValueError):
    folded(**dict(case, cells=3))
