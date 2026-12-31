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

# Replay the same experiment from three separately sourced acquisition files.
from hashlib import sha256
for lot in study["lots"]:
    del lot["readings"]
for meter in study["shared_instruments"]:
    del meter["references"]
del transfer["readings"]
header = "acquisition,instrument,time_s,lot,row,power,counts,error_counts\n"
train = header+"""zero,M,0,,,0,20,0
open,M,0,,,1,1020,0
black,N,0,,,0,10,0
a,M,0,A,witness,,380,1
b,M,1,B,witness,,381,1
"""
csv = "acquisition,instrument,time_s,standard,counts,error_counts\r\nm,M,2,grey,522,0\r\nn,N,4,grey,1018,0\r\n"
raw = study["raw_csv"] = dict(source="fit",text=train,
    holdout=dict(source="blind",text=header+"c,N,5,C,witness,,745,1\n"),
    standards=dict(source="cal",text=csv))
assert run()==("feasible",posterior,witness)
assert "readings" not in transfer
assert process_lots.solve(**study)["raw_csv"]["standards"]==dict(
    source="cal",sha256=sha256(csv.encode()).hexdigest(),lines={"m":2,"n":3})
# ±5 counts on N means gain 1990..2010 for power .5, predicting
# 25+0.36*g at t=5. The reserve lot does not narrow this prediction.
raw["standards"]["text"] = csv.replace("1018,0","1018,5")
_,band,_ = run()
train = process_lots.solve(**study,calibration_ranges=True)["models"][1]["shared_training"]
assert train["outer_calibration"][1]["gain_counts"]==[1990,2010]
print(band)
assert abs(band[0]-741.4)<1e-5 and abs(band[1]-748.6)<1e-5
for bad in (csv.replace("grey","red"),csv.replace("n,N","c,N"),
            csv.replace("N,4","N,11"),csv.replace("1018,0","1018,-1"),csv.replace("n,N","n,M")):
    raw["standards"]["text"] = bad
    try:
        run()
    except ValueError:
        continue
    raise AssertionError(bad)
