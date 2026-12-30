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


def transmission_share():
    case = simulate(250000)["request"]
    joint = case["footprint"]["spot_marginals"]
    joint.update(quantity="T",share_nm=600)
    measured = solve(case)["result"]["scenarios"][0]["footprint"]["coupling"]
    del joint["monitor"]
    free = solve(case)["result"]["scenarios"][0]["footprint"]["coupling"]
    # All feasible assignments are parameterized by first-spot 600 nm
    # power t in [0,1/3] W. A ratio of affine functions with positive
    # denominator has extrema at endpoints (or is constant).
    left,right = free["coefficients"]
    def bands(t,k):
        return (t*left[0][k]+(1/3-t)*right[0][k],
                (.5-t)*left[1][1-k]+(1/6+t)*right[1][1-k])
    vertices = [bands(t,k) for t in (0,1/3) for k in (0,1)]
    lo,hi = free["spectral_share"]["range"]
    ratios = [s/(s+b) for s,b in vertices]
    assert 0<=min(ratios)-lo<1e-8 and 0<=hi-max(ratios)<1e-8
    signal = min(s for s,b in vertices)
    separate = signal/(signal+max(b for s,b in vertices))
    assert separate<.275<lo<.31<hi
    constrained = measured["spectral_share"]["range"]
    assert .31<constrained[0]<=constrained[1]<=hi+1e-8
    red = dict(wavelength_nm=600,qe=[.39,.41])
    green = dict(wavelength_nm=550,qe=[.79,.81])

    def detect(lines):
        joint["detector"] = dict(source="synthetic receiver",uniform_over_rays=True,lines=lines)
        return solve(case)["result"]["scenarios"][0]["footprint"]["coupling"]["detector"]

    calibrated = detect([red,green])
    fraction = calibrated["spectral_share"]["range"]
    # Independent conversion from power to photons and primary electrons.
    rates,shares = [],[]
    for t in (0,1/3):
        for i in (0,1):
            for j in (0,1):
                a = bands(t,i)[0]*600e-9*red["qe"][i]/(6.62607015e-34*299792458)
                b = bands(t,1-j)[1]*550e-9*green["qe"][j]/(6.62607015e-34*299792458)
                rates.append(a+b)
                shares.append(a/(a+b))
    for observed,expected in [(fraction,shares),(calibrated["primary_e_s"],rates)]:
        assert 0<=min(expected)-observed[0]<1e-8*max(expected)
        assert 0<=observed[1]-max(expected)<1e-8*max(expected)
    gap = detect([red])
    assert gap["missing_nm"]==[550] and gap["uncalibrated_W"][0]>.16
    assert fraction[1]<.25<lo and gap["spectral_share"]["range"][1]==1
    assert detect([])["spectral_share"]["status"]=="unresolved"
    print("Primary electrons",calibrated["primary_e_s"],fraction,gap["uncalibrated_W"])
    print("Transmission share",separate,[lo,hi],constrained)


if __name__=="__main__":
    transmission_share()
    prepared = [simulate(n) for n in [2500,250000]]
    reports = solve([r["request"] for r in prepared])
    small,large = [r["result"]["scenarios"][0]["footprint"]["coupling"] for r in reports]
    assert small["lower"]["range_W"][1]<.085<small["upper"]["range_W"][0]
    assert large["range_W"][0]>.085
    assert simulate(100,(80,85))["status"]=="unresolved"
    print("Counted pickup",small["range_W"],large["range_W"])
