"""Change one resolution at a time on the synthetic two-arm research camera."""
import numpy as np
from os_photonics import space_pixel

for order, subdivisions, steps in [(3, 2, 12), (5, 2, 12), (3, 4, 12), (3, 2, 24)]:
    job = space_pixel.example()
    job["pixel"]["order"] = order
    job["subdivisions"] = subdivisions
    job["thermal"]["times_s"] = np.linspace(0., 1.5e-6, steps+1).tolist()
    out = space_pixel.solve(**job)
    print(order, subdivisions, steps, out["status"], out["feedback"][-1:])
    if "readout" in out:
        print("fC", np.sum(out["readout"]["photo_C"])*1e15, "peak nm", np.max(out["piston_nm"]))
