"""Independent three-source holdout. #7 8237812389."""
import json
from itertools import product
from os_photonics.cooling_cells import deposit
from os_photonics.top_moment import response
from os_photonics.top_remainder import bounds


def study():
    source = dict(points_m=[[.213e-6,.381e-6,.711e-6], [.815e-6,.647e-6,.328e-6],
                            [.495e-6,.178e-6,.512e-6]], power_W=[1e-12]*3)
    modes = [(0,0), (1,0), (0,1), (1,1), (2,0), (2,2), (3,1), (3,3)]
    for n, mode in product((12,16,24,32,64), modes):
        case = dict(length_m=1e-6, conductivity_W_mK=1., mode=mode)
        boxes = deposit(**source, length_m=case["length_m"], cells=n, method="cubic")
        points = dict(points_m=boxes["points_m"], power_W=boxes["power_W"])
        truth = response(**case, **source)
        center = response(**case, **points)
        grid = response(**case, **points, cells=n)
        limits = bounds(**case, total_W=3e-12, cells=n)
        for key, error in (("deposition_K", center-truth), ("stencil_K", grid-center),
                           ("combined_K", grid-truth)):
            assert abs(error) <= limits[key]+1e-20
        yield dict(n=n, mode=mode, truth_K=truth, center_K=center, grid_K=grid,
                   center_ok=abs(center-truth)<=1e-12, grid_ok=abs(grid-truth)<=1e-12,
                   center_uniform=limits["deposition_K"]<=1e-12,
                   grid_uniform=limits["combined_K"]<=1e-12, **limits)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
