"""One affine meter across three independent lots, with an analytic Airy point."""
from copy import deepcopy
from os_photonics.utilities import guide
from os_photonics.process_lots import solve

study = guide("process_lots")["example"]
meter = dict(id="M",source="synthetic",gain_counts=[900,1100],dark_counts=[0,100],
             drift_counts_s=[-10,10],references=[
                 dict(time_s=0,power=p,counts=20+p*1000,error_counts=0) for p in (0,1)])
study["shared_instruments"] = [meter]
study["job"]["layer_radius_nm"] = [0]
for i, lot in enumerate(study["lots"]):
    # n=2 quarter wave in air R=((4-1)/(4+1))**2
    lot["readings"]["witness"] = dict(time_s=i*10,instrument="M",counts=380+30*i,error_counts=1)
frozen = deepcopy(study)
out = solve(**study)
assert study==frozen and out["status"]=="feasible" and out["retained"]==["2"]
model = out["models"][1]
print(model["shared_joint"])
m, = model["shared_joint"]["witness"]["calibration"]
assert m["gain_counts"]==1000 and m["dark_counts"]==20 and abs(m["drift_counts_s"]-3)<=.05
study["lots"][-1]["readings"]["witness"]["counts"] += 10
bad = solve(**study)
assert bad["status"]=="excluded" and bad["retained"]==out["retained"]
assert model["shared_training"]==bad["models"][1]["shared_training"]
assert model["holdouts"]==bad["models"][1]["holdouts"]
# Without the later training lot the reserve can be fit.
pair = deepcopy(study)
del pair["lots"][1]
assert solve(**pair)["status"]=="feasible"
study["lots"][1]["readings"]["witness"]["counts"] = 500
assert solve(**study)["status"]=="no_training_model"
wide = deepcopy(frozen)
wide["job"]["layer_radius_nm"] = [5]
wide["max_groups"] = 1
uncertain = solve(**wide)
assert uncertain["status"]=="possible" and uncertain["models"][1]["shared_joint"]["budget"]
wide["max_groups"] = 1024
assert solve(**wide)["status"]=="feasible"
