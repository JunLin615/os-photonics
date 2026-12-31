"""A shared unknown standard calibrates a second instrument without holdouts."""
from os_photonics import process_lots
from os_photonics.utilities import guide

study = guide("process_lots")["example"]
study["job"]["layer_radius_nm"] = [0]

def counts(instrument,time_s,counts,error_counts=0):
    return dict(instrument=instrument,time_s=time_s,counts=counts,error_counts=error_counts)

for lot,obs in zip(study["lots"],[counts("M",0,380,1),counts("M",1,381,1),counts("N",5,745,1)]):
    lot["readings"] = dict(witness=obs)
study["shared_instruments"] = [
    dict(id="M",source="synthetic",gain_counts=[900,1100],dark_counts=[0,100],
         drift_counts_s=[1,1],valid_s=[0,10],references=[
             dict(time_s=0,power=p,counts=20+p*1000,error_counts=0) for p in (0,1)]),
    dict(id="N",source="synthetic",gain_counts=[1800,2200],dark_counts=[0,50],
         drift_counts_s=[-2,-2],quadratic_counts_s2=[1,1],valid_s=[0,10],
         references=[dict(time_s=0,power=0,counts=10,error_counts=0)])]
study["forecast_counts"] = [dict(instrument="N",time_s=5,lot="C",row="witness")]
def run():
    out = process_lots.solve(**study)
    model = out["models"][1]
    return out["status"],model["blind_counts"][0]["counts"],model["shared_training"]["witness"]
status,prior,_ = run()
transfer = dict(id="grey",source="synthetic",fraction=[.2,.8],
                readings=[counts("M",2,522),counts("N",4,1018)])
study["transfer_standards"] = [transfer]
status,posterior,witness = run()
print(prior,posterior,witness)
assert status=="feasible" and prior[0]<674 and prior[1]>816
assert all(abs(v-745)<1e-5 for v in posterior)
assert witness["standard_fractions"]==dict(grey=.5)
assert witness["calibration"][1]["gain_counts"]==2000
study["lots"][-1]["readings"]["witness"]["counts"] = 760
assert run()==("excluded",posterior,witness)
transfer["readings"][0]["time_s"] = 11
try:
    run()
except ValueError:
    pass
else:
    raise AssertionError("expired calibration")
transfer["readings"][0]["time_s"] = 2
transfer["fraction"] = [.6,.8]
assert process_lots.solve(**study)["status"]=="no_training_model"
# A reference instrument can be used exclusively for the common standard.
transfer["fraction"] = [.2,.8]
for i,lot in enumerate(study["lots"]):
    lot["readings"] = dict(witness=counts("N",i,730-2*i+i*i,1))
assert run()[0]=="feasible"
