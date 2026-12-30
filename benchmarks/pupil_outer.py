"""Joint calibrated outer bounds, #7 comment 8228214992."""
from pupil_common import cases, check
from os_photonics.pupil_outer import Study


if __name__=="__main__":
    for study,data,cal,rays,model,args,fixed,floor,drift,_,truth in cases(Study,False):
        result = study.outer(**args)
        limits = check(data,cal,rays,model,args,result)
        for key,row in result["outer"].items():
            lo,hi = row["residual_W"]
            assert lo<=limits[0]<=limits[1]<=hi and lo<=truth<=hi
            assert all(row["certificates"])
            print(fixed,floor,drift,key,lo,hi,limits[0]-lo,hi-limits[1],flush=True)
