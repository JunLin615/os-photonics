"""Transfer sensitivity of absolute pole constraints with shared calibration."""
from slit_common import groups
from os_photonics.slit_common import compare,_combine,_coefficients


def challenge():
    for g,N,batch,case in groups():
        result = compare(**case)
        config = case["family"]["slit"]["receiver"]
        study = config["study"]
        report = _coefficients(**{k:study[k] for k in ("wavelength_nm","radius_nm","n",
                                                      "max_order","radius_error_nm","index_radius")})
        print(g,N,"baseline",result["poles"]["signed_lower"],result["with_projection"]["signed_lower"])
        for radius in (.0001,.001,.01):
            for mode in ("point","pole","drive","all"):
                labels = [{k:dict(point=k+str(i),pole=k,drive=str(i),all="all")[mode]
                           for k in ("forward","backward")} for i in range(4)]
                out = _combine({},report,config,result["direct"],result["family"]["slit"]["receiver"],
                               case["pole_error"],0.,1e18,32,dict(labels=labels,radius=radius))
                print(g,N,radius,mode,out["status"],out["poles"]["signed_lower"],
                      out["with_projection"]["signed_lower"])


if __name__=="__main__":
    challenge()
