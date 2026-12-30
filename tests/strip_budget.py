"""Active signal, active pump, and failure of the nominal assignment."""
import numpy as np
from os_photonics.strip_budget import limit

y = np.repeat(np.array([[.5,.1],[.8,.8],[.8,.4]])[:,:,None],2,axis=2)
args = dict(depths_nm=[1,2],transmission=y,node_error=0.,interpolation_error=0.,
            electron_weights=[1,1,1],ceiling=.5,signal_floor=.75)
r = limit(**args)
assert abs(r["safe"]["radius"]-.25) < 1e-14
assert r["safe"]["criterion"] == "signal"
assert limit(**dict(args,ceiling=.08))["safe"]["criterion"] == "share"
assert limit(**dict(args,signal_floor=.9))["status"] == "nominal_excluded"
assert limit(**dict(args,node_error=.2))["status"] == "unresolved"
