"""Synthetic simultaneous two-channel monitoring of a coated strip."""
from os_photonics import solve
from os_photonics.spot_counts import prepare


def simulate(n, dark=(0,0)):
    layers = [dict(material_id="H",n=[2,.1],thickness_nm=150),
              dict(material_id="L",n=[1.5,.06],thickness_nm=200)]
    samples = [dict(wavelength_nm=600,angle_deg=30,polarization="s",weight=1),
               dict(wavelength_nm=550,angle_deg=45,polarization="p",weight=2)]
    points = [dict(x_mm=x,y_mm=0,weight=1,delta_nm=[-37.5*x,0]) for x in (0,2)]
    spots = [dict(weight=1,center_x_mm=[x,x],center_y_mm=[0,0],radius_mm=[.5,.001])
             for x in (0,2)]
    monitor = dict(source="synthetic two-channel pickup",wavelength_nm=600,
                   response=[.9,.1],simultaneous=True,saturated=False,
                   ratio=dict(response=[.8,.2],background_response=[.1,.1]))
    joint = dict(source="synthetic equal spots",spots=spots,quantity="selected_A",
                 power_W=1,monitor=monitor)
    window = dict(source="synthetic slope",shape=[128,1],x_mm=[0,2],y_mm=[-.001,.001],
                  slope_nm_per_mm=[37.5,0],error_nm=[0,0],method="taylor",
                  layer_span=[1,2],spot_marginals=joint)
    case = dict(task="tolerance",layers=layers,substrate_n=1,samples=samples,
                scenarios=[dict(id="strip",points=points)],footprint=window)
    observation = dict(noise="poisson",alpha=.05,source="synthetic counts",common_scale=True,
                       numerator=dict(raw_e=9*n//10,dark_mean_e=[0,0]),
                       denominator=dict(raw_e=n,dark_mean_e=dark))
    return prepare(case,observation=observation)


if __name__=="__main__":
    prepared = [simulate(n) for n in [2500,250000]]
    reports = solve([r["request"] for r in prepared])
    small,large = [r["result"]["scenarios"][0]["footprint"]["coupling"] for r in reports]
    assert small["lower"]["range_W"][1]<.085<small["upper"]["range_W"][0]
    assert large["range_W"][0]>.085
    assert simulate(100,(80,85))["status"]=="unresolved"
    print("Counted pickup",small["range_W"],large["range_W"])
