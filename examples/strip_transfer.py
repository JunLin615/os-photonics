"""Finite graded strip to homogeneous x conduction. All inputs synthetic."""
from os_photonics import session
from os_photonics.strip_return import propagate, project_heat
from os_physics import solve


def compare(run,n,center):
    layers = [dict(n=[2.05,.09],thickness_nm=96.),dict(n=[1.45,.05],thickness_nm=185.)]
    out = propagate(run=run,source="synthetic absorbing strip",layer_absorption=True,
                    layers=layers,substrate_n=1.52,wavelength_nm=532.,angle_deg=45.,
                    polarization="s",edge_nm=[-500000,500000],center_nm=center,waist_nm=240000.,
                    slope_per_mm=.01,thickness_nm=250000.,heat_cells=n,panels=1)
    data = out["spatial"]
    assert abs(out["balance_error"])<1e-10 and abs(out["quadrature_error"])<1e-9
    for j,layer in enumerate(out["absorption_by_layer"]):
        assert abs(sum(row[j] for row in data["cell_layer_fractions"])-layer["value"])<1e-11
    # Collapse front film absorption in depth, distribute through a
    # homogeneous 250 um sheet and extrude uniformly over 1 mm of y.
    depth,width,length,k,bath = 250e-6,.001,.001,1.,300.
    h,area = length/n,width*depth
    incident = 1.*width  # 1 W/m along y
    watts = [incident*sum(row) for row in data["cell_layer_fractions"]]
    total = sum(watts)
    assert min(watts)>=0 and abs(total-incident*out["A"])<1e-14
    grid = dict(frame="bench",origin_m=[-length/2,0.,0.],shape=[n,1,1],
                spacing_m=[h,width,depth],k_W_mK=k,faces={"x-":{"temperature_K":bath}},
                generation_W_m3=[v/(area*h) for v in watts])
    result = solve(dict(kind="thermal",grid=grid))
    assert abs(sum(result["environment_W"])-total)<1e-9
    # Continuum insulated-end rise depends on the first moment from x-.
    moment = incident*sum(data["first_moment_nm"])*1e-9+total*length/2
    target = moment/(area*k)
    mapped = sum(v*(i+.5)*h for i,v in enumerate(watts))/(area*k)
    actual = result["temperature_K"][-1]-bath
    assert abs(mapped-actual)<1e-8
    assert abs(mapped-target)<=total*h/(2*area*k)+1e-12
    uniform = total*length/(2*area*k)
    print("Strip transfer",center,n,total,incident*out["side"],target,actual,uniform)
    return target,actual,uniform


with session() as run:
    for center in (-220000.,220000.):
        coarse = compare(run,4,center)
        fine = compare(run,16,center)
        assert abs(coarse[0]-fine[0])<1e-8
        assert (fine[0]-fine[2])*center>0


    # A common coherence must govern all 16 cell loads. Same thermal fixture.
    n = 16
    illumination = dict(run=run,source="synthetic pair",layer_absorption=True,
                       layers=[dict(n=[2.05,.09],thickness_nm=96.),
                               dict(n=[1.45,.05],thickness_nm=185.)],
                       substrate_n=1.52,wavelength_nm=532.,angle_deg=45.,
                       polarization="s",edge_nm=[-500000,500000],center_nm=-140000.,
                       waist_nm=240000.,slope_per_mm=.01,thickness_nm=250000.,
                       heat_cells=n,panels=1,
                       partner=dict(center_nm=140000.,weight=.5,gamma=[0.,0.],radius=.95))
    paired = propagate(**illumination)
    h,area = .001/n,.001*.00025
    weights = [(i+.5)*h*.001/area for i in range(n)]
    response = project_heat(paired,weights=weights,source="insulated end rise K at 1 mW")
    separate = sum(project_heat(paired,weights=[w if i==j else 0 for j in range(n)],
                                source="one cell")["maximum"]["value"]
                   for i,w in enumerate(weights))
    assert separate>response["range"][1]+1e-5
    for endpoint in ("minimum","maximum"):
        row = response[endpoint]
        grid = dict(frame="bench",origin_m=[-.0005,0.,0.],shape=[n,1,1],
                    spacing_m=[h,.001,.00025],k_W_mK=1.,faces={"x-":{"temperature_K":300.}},
                    generation_W_m3=[v*.001/(area*h) for v in row["cell_fractions"]])
        check = solve(dict(kind="thermal",grid=grid))["temperature_K"][-1]-300.
        assert abs(check-row["value"])<1e-8
    print("Common coherence K",response["range"],separate)

    # Independent synthetic through-port calibration at gamma=0.
    meter = dict(source="synthetic synchronized full transmission",port="T",
                 simultaneous=True,saturated=False,
                 range=[paired["T"]-.0001,paired["T"]+.0001])
    def constrain(obs):
        return project_heat(paired,weights=weights,source="temperature rise K",
                            monitor=obs)["conditioned"]
    fit = constrain(meter)
    assert fit["status"]=="bounded"
    assert constrain(dict(meter,saturated=True))["status"]=="unresolved"
    assert constrain(dict(meter,range=[.99,1.]))["status"]=="incompatible"
    assert response["range"][0]<=fit["range"][0]<fit["range"][1]<=response["range"][1]
    # Replay actual extremizing phasors through the optical kernel rather
    # than relying on linear coefficients exported for inverse use.
    for endpoint in ("minimum","maximum"):
        row = fit[endpoint]
        probe = propagate(**dict(illumination,partner=dict(illumination["partner"],gamma=row["gamma"])))
        assert abs(probe["T"]-row["monitor_fraction"])<1e-10
        q = probe["spatial"]["cell_layer_fractions"]
        assert abs(sum(w*sum(c) for w,c in zip(weights,q))-row["value"])<1e-10
    print("Monitor thermal interval",meter["range"],fit["range"])

    reflected = dict(meter,port="R",source="synthetic reflected power",
                     range=[paired["R"]-.0001,paired["R"]+.0001])
    both = constrain([meter,reflected])
    assert both["status"]=="bounded"
    assert fit["range"][0]-1e-11<=both["range"][0]<=both["range"][1]<=fit["range"][1]+1e-11
    print("Dual thermal interval",both["range"],both["maximum"]["monitor_fractions"])

    # Pure arithmetic control: T=.25+.1x, R=.2+.1y,
    # A=.2+.02x+.03y with gamma=x+iy. The two strips cut out
    # an interior rectangle x=[.1,.2], y=[-.3,-.2].
    control = dict(beta=0.,partner=dict(radius=.95),
                   spatial=dict(cell_forms=[dict(diagonal=.2,cross=[.02,-.03])]),
                   ports=dict(T=dict(diagonal=.25,cross=[.1,0],range=[.155,.345]),
                              R=dict(diagonal=.2,cross=[0,-.1],range=[.105,.295])))
    trial = project_heat(control,weights=[1],source="synthetic interior corners",
                         monitor=[dict(meter,range=[.26,.27]),dict(reflected,range=[.17,.18])])
    assert max(abs(v-w) for v,w in zip(trial["conditioned"]["range"],[.193,.198]))<1e-12
