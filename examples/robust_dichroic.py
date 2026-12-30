"""Discrete, equally weighted synthetic bands. No production recommendation."""
import json
from math import sqrt

from os_photonics import solve


def candidate(center):
    layers = []
    for label, n in [("H", 2.15), ("L", 1.45)] * 8:
        material = dict(source="synthetic", samples=[
            [450, n+0.01, 0], [550, n, 0], [900, n-0.02, 0]])
        layers.append(dict(n=material, material_id=label, bounds_nm=[50, 110],
                           thickness_nm=center/4/sqrt(n*n-0.5)))
    return dict(id=f"D{center}", stack=dict(substrate_n=1.52, layers=layers))


def evaluate(angles, wavelengths):
    def samples(band):
        return [dict(angle_deg=a, wavelength_nm=w, polarization=p, weight=1)
                for a in angles for w in band for p in ("s", "p")]

    targets = [
        dict(id="leak", quantity="T", direction="min", weight=1, limit=0.15,
             reduction="worst", samples=samples([532])),
        dict(id="signal", quantity="T", direction="max", weight=1, limit=0.70,
             reduction="mean", samples=samples(wavelengths)),
    ]
    request = dict(task="design", source="synthetic", allowed_materials=["H", "L"],
                   candidates=[candidate(nm) for nm in (480, 490, 500, 510)],
                   scenarios=[dict(id="thick", relative=0.01), dict(id="thin", relative=-0.01)],
                   targets=targets)
    result = solve(request)["result"]
    for design in result["evaluated"]:
        for case in design["cases"]:
            for metric, target in zip(case["metrics"], targets):
                metric["worst_sample"] = target["samples"][metric["worst_index"]]
    return result


if __name__ == "__main__":
    screening = evaluate([42, 45, 48], range(555, 901, 20))
    selected = screening["feasible"][0]
    challenge = evaluate([40, 41, 43, 44, 46, 47, 49, 50], range(550, 901, 10))
    assert selected == "D500" and selected in challenge["feasible"]
    assert "D490" in screening["feasible"] and "D490" not in challenge["feasible"]
    failed = next(d for d in challenge["evaluated"] if d["id"] == "D490")
    thin = next(c for c in failed["cases"] if c["condition"] == "thin")
    leak = thin["metrics"][0]
    assert abs(leak["worst"] - 0.2034920820844492) < 1e-10
    assert leak["worst_sample"]["angle_deg"] == 50
    for label, data in [("screen", screening), ("challenge", challenge)]:
        print(json.dumps(dict(stage=label, selected=selected, feasible=data["feasible"],
                              constraints={d["id"]: d["binding"] for d in data["evaluated"]})))

    # A separate criterion on mean pump leakage, with only the two
    # marginals known. A site weight now denotes incident power.
    stack = candidate(500)["stack"]
    points = [dict(x_mm=x, y_mm=0, relative=.01*x) for x in [-1,1]]
    rays = [dict(wavelength_nm=532, polarization="p", angle_deg=a, weight=1)
            for a in [40,50]]
    coupling = dict(source="synthetic marginal powers", quantity="T")
    study = dict(stack,task="tolerance", samples=rays, transport=coupling,
                 scenarios=[dict(id="gradient",points=points)])
    result = solve(study)["result"]["scenarios"][0]
    box = result["transport"]
    independent = result["mean"]["T"]
    assert box["minimum"]["value"] < independent < .06 < box["maximum"]["value"]
    assert abs(independent-sum(box["range"])/2) < 1e-11
    print("532 nm p", independent, box)
    # A blocked pair plus exact marginal balance pins the remaining flow.
    fixed = dict(coupling,allowed=[[True,False],[True,True]])
    locked = solve(dict(study,transport=fixed))["result"]["scenarios"][0]["transport"]
    assert locked["range"][1] < .06
    assert locked["maximum"]["flow"] == [[.5,0],[0,.5]]

    # Independent finite enumeration with unequal integer marginal weights.
    from itertools import permutations
    samples = rays + [dict(rays[0],angle_deg=45,weight=2)]
    sites = points + [dict(x_mm=0,y_mm=0,weight=2)]
    test = dict(study,samples=samples,scenarios=[dict(id="three",points=sites)])
    match = solve(test)["result"]["scenarios"][0]["transport"]
    ids = (0,1,2,2)
    possibilities = [sum(match["response"][i][j] for i,j in zip(ids,order))/4
                     for order in permutations(ids)]
    for key,goal,sign in [("minimum",min(possibilities),1),("maximum",max(possibilities),-1)]:
        witness = match[key]
        assert abs(witness["value"]-goal)<1e-12
        assert abs(witness["dual"]-goal)<1e-12
        for i,row in enumerate(match["response"]):
            for j,value in enumerate(row):
                assert sign*(value-witness["sites"][i]-witness["rays"][j]) >= -1e-12
    try:
        bad = dict(coupling,allowed=[[True,False,False],[False,True,True],[True,False,False]])
        solve(dict(test,transport=bad))
    except ValueError as error:
        assert "Incompatible" in str(error)
    else:
        raise AssertionError("marginals incompatible with allowed pairs")

    # Synthetic monitor with independently known common ray registration.
    def condition(case, interval):
        monitor = dict(source="synthetic synchronized line", quantity="T",
                       wavelength_nm=560, range=interval)
        data = solve(dict(case,transport=dict(coupling,monitor=monitor)))
        return data["result"]["scenarios"][0]["transport"]["conditioned"]

    observed = condition(study,[.29,.30])
    assert observed["status"] == "bounded"
    assert observed["target_range"][1] < .054
    assert condition(study,[.39,.40])["status"] == "incompatible"
    print("560 nm monitor", observed)
    band = [.25,.255]
    observed = condition(test,band)
    # Extreme points of the unconstrained 4x4 assignment polytope project
    # to a polygon. Enumerate every chord crossing either monitor edge.
    def projected(matrix,order):
        return sum(matrix[i][j] for i,j in zip(ids,order))/4

    hull = [(projected(observed["monitor_response"],order), y)
            for order,y in zip(permutations(ids),possibilities)]
    values = [y for x,y in hull if band[0] <= x <= band[1]]
    for x,y in hull:
        for u,v in hull:
            for edge in band:
                if x < edge < u:
                    values.append(y+(v-y)*(edge-x)/(u-x))
    for endpoint,goal in [("minimum",min(values)),("maximum",max(values))]:
        point = observed[endpoint]
        assert abs(point["y"]-goal)<1e-10 and abs(point["dual"]-goal)<1e-10
        assert band[0]-1e-12 <= point["x"] <= band[1]+1e-12

    # Keep both marginals, but allow a bounded fraction to change pairing.
    def registered(case, interval, tv):
        monitor = dict(source="synthetic co-registration test", quantity="T",
                       wavelength_nm=560, range=interval, max_tv=tv)
        data = solve(dict(case,transport=dict(coupling,monitor=monitor)))
        t = data["result"]["scenarios"][0]["transport"]
        box = t["registration"]
        for key in ["lower_example","upper_example"]:
            record = box[key]
            f,g = record["target"],record["monitor"]
            for plan in (f,g):
                for rows,weights in [(plan,t["site_fractions"]),(zip(*plan),t["ray_fractions"])]:
                    assert all(abs(sum(row)-w)<1e-12 for row,w in zip(rows,weights))
            dist = sum(abs(a-b) for u,v in zip(f,g) for a,b in zip(u,v))/2
            assert abs(record["tv"]-dist)<1e-12 and dist <= tv+1e-12
            def power(plan,response):
                return sum(a*b for u,v in zip(plan,response) for a,b in zip(u,v))
            reading = power(g,t["conditioned"]["monitor_response"])
            assert interval[0]-1e-12 <= reading <= interval[1]+1e-12
            actual = power(f,t["response"])
            assert box["range"][0] <= actual <= box["range"][1]
        return box

    small = registered(study,[.29,.30],.2)
    large = registered(study,[.29,.30],.4)
    assert small["range"][1] < .06 < large["upper_example"]["value"]
    # With two equal marginals the total variation distance is exactly
    # the difference in fractions assigned to the off-diagonal plan.
    span = box["maximum"]["value"]-box["minimum"]["value"]
    assert abs(small["residual"]["span"]-span)<1e-9
    registered(test,band,.1)
    print("Color pairing",small["range"],large["upper_example"])

    tiles = dict(source="synthetic calibrated footprint translation",
                 size_mm=[[2,2],[2,2]], shift_mm=[[.5,0],[.5,0]])
    monitor = dict(source="synthetic pre-stop normalization",quantity="T",
                   wavelength_nm=560,range=[.305,.310],tiles=tiles)
    shifted = solve(dict(study,transport=dict(coupling,monitor=monitor)))
    moved = shifted["result"]["scenarios"][0]["transport"]
    aligned = condition(study,monitor["range"])
    assert aligned["target_range"][1] < .06 < moved["conditioned"]["target_range"][0]
    assert moved["tiles"]["outside"] == [[0,0],[.25,.25]]
    # Four equal strips per tile. One moves into the adjacent tile,
    # one exits the aperture. Never renormalize the surviving seven.
    for endpoint in ["minimum","maximum"]:
        fit = moved["conditioned"][endpoint]
        a,b = fit["flow"]
        local = aligned["monitor_response"]
        reading = sum((3*a[j]*local[0][j]+(a[j]+3*b[j])*local[1][j])/4
                      for j in range(2))
        assert abs(reading-fit["x"])<1e-12
        assert abs(sum(b)/4-.125)<1e-12
    print("Monitor shift",aligned["target_range"],moved["conditioned"]["target_range"])

    def uncertain(interval, end):
        geometry = dict(tiles,shift_mm=[[0,0],[0,0]],offset_x_mm=[0,end])
        probe = dict(monitor,range=interval,tiles=geometry)
        result = solve(dict(study,transport=dict(coupling,monitor=probe)))
        return result["result"]["scenarios"][0]["transport"]["conditioned"]

    drift = uncertain([.305,.31],.5)
    assert drift["minimum"]["y"] < .06 < drift["maximum"]["y"]
    # Every edge-contact sample misses the monitor, yet both free
    # assignments work at distinct partial-overlap translations.
    interior = uncertain([.01,.011],4)
    assert interior["knot_status"] == ["incompatible"]*3
    assert interior["status"] == "bounded"
    for key in ["minimum","maximum"]:
        point = interior[key]
        assert abs(point["y"]-box[key]["value"])<1e-11
        d = point["offset_x_mm"]
        assert 2 < d < 4
        # Only original left tile can still illuminate the right one.
        reading = (4-d)/2*sum(v*w for v,w in zip(point["flow"][0],local[1]))
        assert abs(reading-point["x"])<1e-12
    assert uncertain([.85,.90],4)["status"] == "incompatible"
    print("Interior translations",interior)

    geometry = dict(tiles,shift_mm=[[0,0],[0,0]],offset_x_mm=[0,.1],offset_y_mm=[-1,1])
    probe = dict(monitor,range=[.20,.21],tiles=geometry)
    study2 = solve(dict(study,transport=dict(coupling,monitor=probe)))
    planar = study2["result"]["scenarios"][0]["transport"]["conditioned"]
    assert len(planar["offsets_mm"]) == 6
    for key in ["minimum","maximum"]:
        point = planar[key]
        assert abs(point["y"]-box[key]["value"])<1e-11
        u,v = point["offset_x_mm"]/2,abs(point["offset_y_mm"])/2
        left,right = point["flow"]
        reading = (1-v)*sum((1-u)*left[j]*local[0][j]+
                              (u*left[j]+(1-u)*right[j])*local[1][j] for j in range(2))
        assert abs(reading-point["x"])<1e-12
        assert .20-1e-12 <= reading <= .21+1e-12


def receiver_case(center, cells):
    stack = candidate(center)["stack"]
    rays = [dict(wavelength_nm=w,angle_deg=a,polarization=p,weight=1)
            for w,a,p in [(532,50,"p"),(650,40,"s"),(800,45,"p")]]
    spots = [dict(weight=1,center_x_mm=[x,x],center_y_mm=[0,0],radius_mm=[.3,.0005])
             for x in [-.7,.7]]
    detector = dict(source="synthetic primary QE",uniform_over_rays=True,
                    lines=[dict(wavelength_nm=w,qe=eta) for w,eta in [(532,.8),(650,.4),(800,.2)]])
    joint = dict(source="synthetic uncut marginals",quantity="T",share_nm=532,
                 spots=spots,power_W=.001,detector=detector)
    footprint = dict(source="synthetic strip",shape=[cells,1],x_mm=[-1,1],y_mm=[-.001,.001],
                     slope_nm_per_mm=[.01000001*r["thickness_nm"] for r in stack["layers"]],
                     error_nm=[0]*16,spot_marginals=joint)
    points = [dict(x_mm=x,y_mm=0,relative=.01*x) for x in [-1,1]]
    return dict(stack,task="tolerance",samples=rays,footprint=footprint,
                scenarios=[dict(id="strip",points=points)])


def integrated_power(center, ray, spot, plate_nm=None, nodes=512):
    # A realizable map. Integrate a characteristic-matrix solution of
    # eight identical pairs at a common linear thickness gradient.
    from math import sin, cos, pi, radians, erf, exp
    w = ray["wavelength_nm"]
    transverse = sin(radians(ray["angle_deg"]))
    def admittance(n):
        z = sqrt(n*n-transverse**2)
        return z if ray["polarization"]=="s" else n*n/z
    front,back = admittance(1),admittance(1.52)
    pair = []
    for n in (2.15,1.45):
        index = n+(.0001*(550-w) if w<550 else .02*(550-w)/350)
        phase = pi/2*center/w*sqrt((index**2-transverse**2)/(n*n-.5))
        pair.append((phase,admittance(index)))
    def local(x):
        e,h = 1,back
        exit_y = back
        if plate_nm is not None:
            exit_y = front
            phase = 2*pi*plate_nm*sqrt(1.52**2-transverse**2)/w
            c,s = cos(phase),1j*sin(phase)
            e,h = c+s*front/back,c*front+s*back
        for phase,y in pair[::-1]*8:
            angle = phase*(1+.01*x)
            c,s = cos(angle),1j*sin(angle)
            e,h = c*e+s*h/y,c*h+s*y*e
        return 4*front*exit_y/abs(front*e+h)**2
    step = 2/nodes
    integral = 0.
    for tick in range(nodes):
        x = -1+(tick+.5)*step
        integral += exp(-2*((x-spot)/.3)**2)*local(x)
    return step*sqrt(2/pi)/.3*erf(2*sqrt(2))*integral


if __name__=="__main__":
    for center in (500,510):
        assert f"D{center}" in challenge["feasible"]
        cases = [receiver_case(center,n) for n in (16,64)]
        coarse,fine = [r["result"]["scenarios"][0]["footprint"]["coupling"] for r in solve(cases)]
        for i,x in enumerate((-.7,.7)):
            for ray,(a,b) in zip(cases[1]["samples"],fine["coefficients"][i]):
                assert a<=integrated_power(center,ray,x)<=b
        for box in (coarse,fine):
            assert box["spectral_share"]["range"][1]<.08
            low,high = box["detector"]["spectral_share"]["range"]
            assert (low>.08 if center==500 else high<.08)
        print("Strip detector",center,fine["spectral_share"]["range"],[low,high])

    # Bare back face. Bounds cover unknown round-trip phase. Test
    # realizability separately with a single common plate thickness.
    plate = dict(receiver_case(510,64),substrate_thickness_nm=500000)
    mu_cases = [dict(plate,coherence=m) for m in (0,1)]
    averaged,envelope = [r["result"]["scenarios"][0]["footprint"]["coupling"]
                         ["detector"]["spectral_share"]["range"] for r in solve(mu_cases)]
    assert averaged[1]<.08 and envelope[0]<.08<envelope[1]

    def common_sheet(h,nodes):
        weights = []
        for ray,eta,left in zip(plate["samples"],(.8,.4,.2),(1,.5,0)):
            power = (left*integrated_power(510,ray,-.7,h,nodes)+
                     (1-left)*integrated_power(510,ray,.7,h,nodes))
            weights.append(power*eta*ray["wavelength_nm"])
        return weights[0]/sum(weights)

    for h,expected in [(500000,.0614416),(500100,.0901481)]:
        coarse,fine = [common_sheet(h,n) for n in (128,256)]
        assert abs(coarse-fine)<2e-7 and abs(fine-expected)<1e-7
        assert envelope[0]<fine<envelope[1]
        print("Common plate",h,coarse,fine,averaged,envelope)
