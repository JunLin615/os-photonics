"""Joint calibration vertex search, #7 comment 8228268053."""
from fractions import Fraction as F
from pupil_common import cases, check
from os_photonics.pupil_signs import Study


if __name__=="__main__":
    for study,data,cal,rays,model,args,fixed,floor,drift,_,truth in cases(Study,False):
        if fixed:
            continue
        result = study.search(**args)
        lo,hi = result["outer"]["shared"]["residual_W"]
        a,b = map(lambda x:float(F(x)),result["sampled_extrema_W"])
        print(floor,drift,result["signs"],a,b,a-lo,hi-b,flush=True)
        for sample in result["samples"]:
            prediction = result["prediction"]
            view = dict(prediction,spectrum=dict(prediction["spectrum"],witness=sample["calibration"]))
            limits = check(data,cal,rays,model,args,
                           dict(prediction=view,status="witnessed",joint_at_witness=sample["edges"]))
            assert lo<=limits[0]<=limits[1]<=hi
