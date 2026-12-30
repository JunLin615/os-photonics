"""Independent D510 rear-plane challenge under bounded allocation error. #7 8236171628."""
from fractions import Fraction as F
import json
from os_photonics.plate_coupling import vertices
from strip_y import LINES, paths


def transmission(h, panels):
    return [[sum(paths((w,a,p,left,eta),h,0.,panels)).real for left in (1.,0.)]
            for w,a,p,_,eta in LINES]


def metrics(pair, allocation):
    t = [float(f)*a+(1-float(f))*b for f,(a,b) in zip(allocation,pair)]
    counts = [y*line[0]*line[4] for y,line in zip(t,LINES)]
    return dict(left=list(map(float,allocation)), T=t, share=counts[0]/sum(counts),
                signal=(t[1]+t[2])/2)


def study():
    for h in [*range(499500,500501,10),499665.52734375]:
        coarse, fine = (transmission(h,n) for n in (4,8))
        err = max(abs(x-y) for a,b in zip(coarse,fine) for x,y in zip(a,b))
        split = "training" if h%100 == 0 or h%1 else "held" if h%100 == 50 else "extra"
        for r in map(F,("0",".001",".005",".01")):
            alloc = vertices(powers=[1]*3,left_power=F(3,2),
                             left_bounds=[[0,r],[F(".5")-r,F(".5")+r],[1-r,1]])
            scores = [metrics(fine,f) for f in alloc]
            pump = max(scores,key=lambda a:a["share"])
            signal = min(scores,key=lambda a:a["signal"])
            yield dict(depth_nm=h, split=split, radius=float(r), refinement=err, T=fine,
                       pump=pump, signal=signal, within=pump["share"] <= .08 and signal["signal"] >= .70)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row,allow_nan=False))
