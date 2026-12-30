"""Independent detector gains with uncertain annulus geometry."""
from slit_detector_split import groups,linked,compare,quarter,scores


def run():
    for g,N,_,case in groups():
        if N!=10**14:
            continue
        args = linked(case)
        study = args["family"]["slit"]["receiver"]["study"]
        for delta in (0.,.001,.01):
            for ring in args["annuli"]:
                ring["annular_edge_deg"] = [[delta]*2]*2
            for mode in ("separate","shared"):
                for common in ((False,True) if delta else (False,)):
                    out = compare(**args,annular_radius=.001,annular_gain=mode,
                                  shared_edges=common,refine=True)
                    for i,parent in enumerate(out["refinement"]["regions"]):
                        if parent["status"]=="excluded":
                            pairs = [(parent["detectors"]["signed_lower"],parent["all"]["signed_lower"])]
                        else:
                            cells = quarter(study,i)
                            if not g:
                                cells = [c for c in cells if
                                         abs(142.08-c["radius_nm"])<=c["coefficient_range"]["radius_error_nm"]
                                         and abs(1.5+.01j-complex(*c["n"]))<=c["coefficient_range"]["index_radius"]]
                            pairs = list(scores(args,out,cells,mode=mode,shared_edges=common))
                        print(g,delta,mode,common,i,pairs,flush=True)


if __name__=="__main__":
    run()
