"""Independent Malus mixtures and rotated lobes, issue #7 comment 8223082319."""
from math import cos, sin, radians
from analyzer_swap import scan, args, reference
from os_photonics.analyzer_swap import solve
from os_photonics.pupil_roll import transport


def calibration(angle):
    rows = []
    for a in (0,45,22.5):
        x = radians(a+angle-2)
        f = .9*cos(x)**2+.1*sin(x)**2
        rows.append(dict(analyzer_deg=a, reference_deg=0, split="holdout" if a==22.5 else "fit",
                         share=[f-.005,f+.005]))
    return dict(source="synthetic independent linear reference", contrast=[.7,.9],
                reference_roll_deg=[1,3], readings=rows), f


if __name__ == "__main__":
    for q,u,v,angle in ((.6,-.4,.5,7),(-.5,.7,.2,-12),(.3,.2,-.7,35)):
        target_counts, _ = scan((q,u,v))
        alignment, truth = calibration(angle)
        r = solve(**args, analyzer=target_counts, alignment=alignment)
        rows = alignment["readings"]
        wrong = dict(alignment, readings=rows[:-1]+[dict(rows[-1],share=[.02,.03])])
        bad = solve(**args, analyzer=target_counts, alignment=wrong)
        lab = r["lab"]
        share = lab["alignment"]["holdout"][0]["share_hull"]
        # Rotate the 2x2 real coherency matrix, separate from the sweep.
        x, y = cos(radians(angle)),sin(radians(angle))
        xx,yy,xy = (1+q)/2,(1-q)/2,u/2
        Q = 2*(xx*x*x+yy*y*y-2*x*y*xy)-1
        U = 2*((xx-yy)*x*y+(x*x-y*y)*xy)
        coarse, fine = [reference(-Q,U,n) for n in (5,10)]
        row = r["joint"]["budget"]["shared_all"]
        print(angle,lab["alignment"]["absolute_deg"],share,truth,lab["status"],bad["status"])
        print(Q,U,coarse,fine,row["residual_W"],r["status"])
        assert r["joint"] == bad["joint"]
        assert all(a*Q+b*U >= lo and a*Q+b*U <= hi for a,b,lo,hi in lab["projections"])
        assert row["residual_W"][0] <= fine <= row["residual_W"][1]
        unrestricted = transport(**lab["instrument"], alignment=dict(alignment, reference_roll_deg=None))
        assert unrestricted["alignment"]["absolute_deg"] == [[-90.,90.]]
        print("No reference",unrestricted["Q"],unrestricted["U"])
        assert lab["status"] == "not_excluded" and share[0] <= truth <= share[1]
        assert bad["status"] == "holdout_mismatch"
        assert r["status"] == {7:"below",-12:"above",35:"unresolved"}[angle]
        for a,b,lo,hi in unrestricted["projections"]:
            extent = ((q*q+u*u)*(a*a+b*b))**.5
            assert lo <= -extent and hi >= extent
