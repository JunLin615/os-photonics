"""Export the fixed #1419 third geometry with the #1399 direct raw frames."""
import json
from slit_pixel_range import detector,R,INDEX
from slit_edge_witness import DRIVES,point,annulus,groups,linked
from slit_pixel_energy import integrate
from slit_visible_witness import GAIN


def example():
    angles,weights = detector()
    case = next(c for g,n,_,c in groups() if g==.001 and n==10**14)
    args = linked(case)
    exposures = []
    for drive,scan,ring in zip(DRIVES,args["scans"],args["annuli"],strict=True):
        pixels = integrate(angles,weights,.35,142.08,.001,drive,16,24)/GAIN
        rings = annulus(142.08,.001,[4,10],16,24,True,drive)
        exposures.append(dict(counter=point(drive),scan=scan,ring=ring,
                              visible=[[point(z) for z in row] for row in pixels],
                              annular=list(map(point,rings))))
    return dict(source="synthetic #1399 direct scans and #1419 third geometry",
                radius_nm=R,index=INDEX,center_shift_deg="-.0005430367639804511",
                half_change_deg=".01",annuli_deg=[[4,10],[4,10]],
                visible_gain=["1.0004990081283332979",".00039193591652193555"],
                annular_gain=["1.0004794816691236",".0003519056592650652"],
                weights=[[[point(z) for z in bins] for bins in row] for row in weights],
                exposures=exposures)


if __name__=="__main__":
    print(json.dumps(example(),allow_nan=False,separators=(",",":")))
