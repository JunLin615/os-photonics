"""One lossless film, two paths to a common incoherent detector."""
from os_photonics import solve
from os_photonics.film_accept import readout

s = [[1,0],[0,0]]
band = dict(id="r",angle_deg=0,range_nm=[599.99,600.01],polarization=s,analyzer=s,
            quantity="r_analyzed",incident_W=.001,responsivity_A_W=[1.,1.])
stack = dict(substrate_n=1.5,layers=[dict(n=2,thickness_nm=40)])
args = dict(source="synthetic",bins=[band,dict(band,id="t",quantity="t_analyzed")],
            limits_A=[.95e-3,1.05e-3],scale_range=[.65,1.35])
edges = [o["result"] for o in solve([dict(task="film",substrate_n=1.5,
         angle_deg=0,wavelength_nm=600,polarization="s",layers=[dict(n=2,thickness_nm=d)])
         for d in [26,54]])]
# Independent extrema would violate both limits even with exact optics.
assert edges[0]["R"]+edges[1]["T"]<.95 and edges[1]["R"]+edges[0]["T"]>1.05
assert readout(stack,**args)["status"]=="unresolved"
for options in [{},dict(scale_range=[1,1],layer_errors_nm=[[-14,14]])]:
    result = readout(stack,max_process_boxes=64,**dict(args,**options))
    print(result["process_splits"],result["current_A"])
    assert result["status"]=="pass"
    spans = sorted(box["layer_errors_nm"][0] if options else box["scale_range"]
                   for box in result["process_boxes"])
    assert spans[0][0]==(-14 if options else .65)
    assert spans[-1][1]==(14 if options else 1.35)
    assert all(a[1]==b[0] for a,b in zip(spans,spans[1:]))
    for box in result["process_boxes"]:
        assert box["current_A"][0]<=.001<=box["current_A"][1]
