"""Eight spectral component powers, issue #7 comment 8223626408."""
from pupil_color import simulate, args
from os_photonics.pupil_color import solve

reference = [simulate(sign)[2] for sign in (1,-1)]
source = simulate(1)[0]
del source["basis_stokes"]
source["mixture_axes"] = [[1,0,0],[-1,0,0]]
spectrum = source["frames"][:3]


def pair(name,curve,blue,split):
    # Integrate normalized one-sided triangles by their centroids.
    # The throughput is flat on each of the two illuminated segments.
    t,c = 0.,0.
    for wavelength,power,x in ((525+1/3,curve[0],blue),(539-1/3,curve[-1],1-blue)):
        photons = 5e5*wavelength*power/532
        t += photons*x
        c += photons*(1-x)
    return dict(id=name,T=round(t),C=round(c),gain_ratio=[1,1],analyzer_quv=[1,0,0],
                efficiency_T=[[p,p] for p in curve],efficiency_C=[[p,p] for p in curve],split=split)


for blue in (.95,.05,.5):
    optical = blue*reference[0]+(1-blue)*reference[1]
    red = pair("red",[.1,.1,.9,.9],blue,"fit")
    blue_test = pair("blue",[.9,.9,.1,.1],blue,"fit")
    white = pair("white",[1,1,1,1],blue,"holdout")
    share = ((525+1/3)*blue+(539-1/3)*(1-blue))/1064
    study = dict(source,frames=spectrum+[blue_test,red,white])
    report = solve(**args,spectrometer=study)
    perturbed = dict(study,frames=study["frames"][:-1]+[dict(white,T=white["T"]+200000)])
    bad = solve(**args,spectrometer=perturbed)
    predicted = report["spectrum"]["holdout"][0]["share"]
    print(blue,share,predicted,optical,report["residual_W"],report["status"],bad["status"],
          len(report["vertex_residual_W"]))
    assert report["vertex_residual_W"]==bad["vertex_residual_W"]
    assert predicted[0] <= share <= predicted[1] and predicted[1]-predicted[0] <= .05
    assert report["spectrum"]["status"]=="not_excluded" and bad["status"]=="holdout_mismatch"
    if blue != .5:
        assert report["status"]==("below" if blue>.5 else "above")
    assert report["residual_W"][0] <= optical <= report["residual_W"][1]
    if blue == .95:
        free = solve(**args,spectrometer=dict(source,frames=spectrum+[white]))
        print("No spectral analyzer fit",free["residual_W"],len(free["vertex_residual_W"]))
        assert free["residual_W"][0] < min(reference) < max(reference) < free["residual_W"][1]
