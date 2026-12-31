"""Synthetic oblique pixel and finite-area transfer to a split receiving face."""
from math import isclose
from os_photonics.aperture_camera import solve
from os_photonics.camera_heat import convert
from os_photonics.utilities import guide
from os_physics import solve as physics

camera = solve(**guide("aperture_camera")["example"])
bands = [dict(wavelength_nm=w, absorptance=a, heat_fraction=h) for w,a,h in
         [(500,.8,.25), (600,.5,1)]]
output = convert(camera, source="synthetic pixel film", kind="synthetic", bands=bands)
heat = output["heat"]
# Independent bench geometry, outward normals opposite u cross v.
nodes = [[x*80e-9,y*100e-9,(2000-x*60)*1e-9] for x,y in [(-1,-1),(1,-1),(1,1),(-1,1)]]
mesh = dict(kind="transfer", operation="footprints", mesh_frame="bench", tolerance_m=1e-12,
            nodes_m=nodes, triangles=[[0,2,1],[0,3,2]])
for triangles in (mesh["triangles"], mesh["triangles"][:1]):
    mapped = physics(dict(mesh, triangles=triangles, **heat))
    factors = [2,1,2,1] if len(triangles) == 2 else [1,1,1,0]
    for actual, count in zip(mapped["nodal_power_W"], factors):
        assert isclose(actual, heat["total_W"]*count/6, rel_tol=1e-10, abs_tol=1e-30)
    assert isclose(mapped["unmapped_W"], heat["total_W"]*(1-len(triangles)/2),
                   rel_tol=1e-10, abs_tol=1e-26)
    print(output["covered_absorbed_W"], heat["total_W"], mapped["nodal_power_W"], mapped["unmapped_W"])
