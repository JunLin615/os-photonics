"""A tilted joint changes material at two distinct heights."""
import numpy as np
from os_photonics import hybrid_solid
from os_photonics.utilities import guide

case = guide("hybrid_loop")["example"]
layer = case["band"]["parameters"]["layers"][0]
solid = case["settings"]["mechanics"]["solid"]
nodes = np.array(solid["nodes_m"])
motion = np.zeros_like(nodes)
motion[:,2] = .04*nodes[:,0]
result = dict(kind="solid",frame="bench",displacement_m=motion.tolist(),
              deformed_m=(nodes+motion).tolist())
layers = [dict(layer,length_nm=200,core_mask=[[False,True]]),
          dict(layer,length_nm=300,core_mask=[[True,False]])]
request = dict(layers=layers,solid=solid,result=result,tolerance_m=1e-16,snap_nm=.1)
for track in (False,True):
    profile = hybrid_solid.relief_stack(**request,sweep=track,track_clad=track)
    np.testing.assert_allclose(profile["planes_nm"],[2.5,197.5,202.5,497.5])
    assert profile["column_sections"]==[[-1,0],[1,0],[1,-1]]
    if track:
        assert profile["clad_sections"]==[[0,-1],[-1,-1],[-1,1]]
# Reversing the tilt leaves an axial gap requiring an explicit spacer.
result.update(displacement_m=(-motion).tolist(),deformed_m=(nodes-motion).tolist())
with np.testing.assert_raises_regex(ValueError,"unoccupied slab"):
    hybrid_solid.relief_stack(**request)
