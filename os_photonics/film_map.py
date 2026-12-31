"""Registered deposition maps, spectrometer calibration and held currents."""
from itertools import combinations
from math import fsum, isclose

from .film_accept import check, readout
from .finite_aperture import _number


def _weights(values):
    if (not values or any(not _number(x) or x<=0 for x in values)
            or not isclose(fsum(values),1.,abs_tol=1e-12,rel_tol=0)):
        raise ValueError("positive weights must sum to one")


def _extent(b, r, x, width):
    """Extrema relative to the spot centre, including an interior vertex."""
    offsets = [-width,width,0.]
    slope = b+2*r*x
    if r and abs(slope)<=2*abs(r)*width:
        offsets.append(-slope/(2*r))
    values = [u*(slope+r*u) for u in offsets]
    return min(values),max(values)


def _register(plan, positions, fields):
    # Each site is registered again after any flip or carrier change.
    if set(positions)!=set(plan["plates"]) or set(fields)!={r["material"] for r in plan["runs"]}:
        raise ValueError("register each plate and material")
    result,errors = {},{}
    for plate,p in plan["plates"].items():
        slots = p["front"]+p["back"]
        sites = result[plate] = {}
        errors[plate] = {}
        for name,points in positions[plate].items():
            if not name.strip() or len(points)!=len(slots):
                raise ValueError("one chamber point per deposited slot")
            ds = []
            intervals = errors[plate][name] = []
            for (material,_),point,d in zip(slots,points,plan["thickness_nm"][plate]):
                a,b,c,r = fields[material]
                x,y,dx,dy = [*point,0,0] if len(point)==2 else point
                if not all(_number(v) and v>=0 for v in (dx,dy)):
                    raise ValueError("nonnegative rectangular halfwidths required")
                if not all(map(_number,(a,b,c,r,x,y))):
                    raise ValueError("finite chamber coefficients and positions required")
                thickness = d*(a+b*x+c*y+r*(x*x+y*y))
                if not _number(thickness) or thickness<=0:
                    raise ValueError("nonphysical local thickness")
                changes = [d*(u+v) for u,v in zip(_extent(b,r,x,dx),_extent(c,r,y,dy))]
                if not all(_number(thickness+t) and thickness+t>0 for t in changes):
                    raise ValueError("nonphysical thickness within footprint")
                intervals.append(changes)
                ds.append(thickness)
            sites[name] = ds
        if not sites:
            raise ValueError("empty map")
    return result,errors


def _stack(plan, name, ds):
    plate = plan["plates"][name]
    layers = [dict(n=plan["catalog"][m]["layer"]["n"],thickness_nm=d)
              for (m,_),d in zip(plate["front"]+plate["back"],ds)]
    cut = len(plate["front"])
    stack = dict(plate["substrate"],layers=layers[:cut])
    if plate["back"]:
        stack["back_layers"] = layers[cut:]
    return stack


def _score(bounds, limits):
    lo,hi = limits
    a,b = bounds
    if not all(map(_number,(lo,hi,a,b))) or lo>hi or a>b:
        raise ValueError("ordered finite limits required")
    return dict(prediction=bounds,residual=[a-hi,b-lo],
                status="pass" if lo<=a and b<=hi else "fail" if b<lo or hi<a else "unresolved")


def _average(rows):
    return [fsum(w*v[j] for w,v in rows) for j in range(2)]


def _observe(row, plan, maps, h, errors):
    channel = row["channel"]
    if row["role"]=="standard":
        samples = [(1.,row["stack"],None)]
    else:
        p = row["plate"]
        _weights(row["spot"].values())
        samples = [(w,_stack(plan,p,maps[p][s]),errors[p][s] if errors else None) for s,w in row["spot"].items()]
    rows = []
    if channel=="current_A":
        receiver = plan["plates"][p]["receivers"][row["receiver"]]
        for w,stack,changes in samples:
            rows.append((w,readout(stack,layer_errors_nm=changes,**receiver)["current_A"]))
        result = _score(_average(rows),row["limits"])
        result["design_status"] = _score(result["prediction"],receiver["limits_A"])["status"]
        return result
    if channel=="thickness_nm":
        indices = row["layers"]
        if not indices or len(set(indices))!=len(indices):
            raise ValueError("distinct layers required")
        for w,stack,changes in samples:
            layers = stack["layers"]+stack.get("back_layers",[])
            if any(type(i)!=int or not 0<=i<len(layers) for i in indices):
                raise ValueError("invalid thickness slot")
            rows.append((w,[fsum(layers[i]["thickness_nm"]+(changes[i][j] if changes else 0.) for i in indices)
                            for j in (0,1)]))
    else:
        shift,tv,wing = h.get("slit_error",[0.,0.,0.])
        for offset,weight in h["kernel_nm"]:
            for w,stack,changes in samples:
                a,b = row["range_nm"]
                if not all(map(_number,(a,b))) or not 0<a<b:
                    raise ValueError("ordered positive wavelength bin required")
                band = [a+offset-shift,b+offset+shift]
                value = check(stack,id=row["id"],range_nm=band,quantity=channel,
                              polarization=row["polarization"],angle_deg=row["angle_deg"],
                              limits=[0.,1.],layer_errors_nm=changes)["outer"]
                rows.append((weight*w,value))
    gain,zero = h["gauge"] if channel=="thickness_nm" else h["meter"]
    lo,hi = _average(rows)
    if channel!="thickness_nm":
        # Total variation can transfer at most tv between sampled lobes.
        spread = tv*(max(v[1] for _,v in rows)-min(v[0] for _,v in rows))
        lo,hi = (1-wing)*max(0.,lo-spread),(1-wing)*min(1.,hi+spread)+wing
    return _score([gain*x+zero for x in (lo,hi)],row["limits"])


def solve(*, plan, positions_mm, hypotheses, observations, source, kind, permission, training_only=False):
    """Screen only on standards and tracked witnesses, then predict products."""
    if not plan:
        return dict(status="no_passing_schedule")
    if not source.strip() or not permission.strip() or kind not in ("synthetic","measured") or not hypotheses:
        raise ValueError("identify permitted observations and calibration hypotheses")
    ids = set()
    training,held = [],[]
    for row in observations:
        role = row["role"]
        channel = row["channel"]
        fields = {"role","channel","id","limits"}
        if role=="standard":
            fields.add("stack")
            if channel not in ("R","T"):
                raise ValueError("use a known reference spectrum")
        else:
            fields.update(("plate","spot"))
            p = row["plate"]
            if p not in plan["plates"] or role!=("witness" if p in plan["witnesses"] else "blind"):
                raise ValueError("only tracked witnesses can train")
        if channel in ("R","T"):
            fields.update(("angle_deg","polarization","range_nm"))
        elif channel=="thickness_nm":
            fields.add("layers")
        elif channel=="current_A" and role=="blind":
            fields.add("receiver")
        else:
            raise ValueError("unsupported channel or role")
        if set(row)!=fields or not row["id"].strip() or row["id"] in ids:
            raise ValueError("use distinct IDs and matching channel fields")
        ids.add(row["id"])
        (held if role=="blind" else training).append(row)
    if type(training_only)!=bool or (training_only and held):
        raise ValueError("omit blind observations during acquisition planning")
    if (not held and not training_only) or {r["role"] for r in training}!={"standard","witness"}:
        raise ValueError("include reference, witness and independent product data")
    fits,retained = {},{}
    for key,h in hypotheses.items():
        if not key.strip() or set(h)-{"slit_error"}!={"fields","meter","gauge","kernel_nm"}:
            raise ValueError("identify a complete hypothesis")
        shift,tv,wing = h.get("slit_error",[0.,0.,0.])
        if not all(map(_number,(shift,tv,wing))) or shift<0 or not 0<=tv<=1 or not 0<=wing<=1:
            raise ValueError("nonnegative wavelength error and fractional TV/wing bounds required")
        for gain,zero in (h["meter"],h["gauge"]):
            if not _number(gain) or gain<=0 or not _number(zero):
                raise ValueError("positive gain and finite zero required")
        _weights([w for d,w in h["kernel_nm"]])
        if not all(_number(d) for d,w in h["kernel_nm"]):
            raise ValueError("finite spectral offsets required")
        maps,errors = _register(plan,positions_mm,h["fields"])
        fits[key] = {r["id"]:_observe(r,plan,maps,h,errors) for r in training}
        if all(v["status"]!="fail" for v in fits[key].values()):
            retained[key] = maps,errors
    predictions = {}
    for key,(maps,errors) in retained.items():
        blind = {r["id"]:_observe(r,plan,maps,hypotheses[key],errors) for r in held}
        violations = []
        for p,sites in maps.items():
            plate = plan["plates"][p]
            for site,ds in sites.items():
                for i,((m,_),d) in enumerate(zip(plate["front"]+plate["back"],ds)):
                    lo,hi = plan["catalog"][m]["layer"]["bounds_nm"]
                    a,b = errors[p][site][i]
                    if not lo<=d+a<=d+b<=hi:
                        violations.append(dict(plate=p,site=site,index=i,actual_nm=d,range_nm=[d+a,d+b],bounds_nm=[lo,hi]))
        predictions[key] = dict(thickness_nm=maps,layer_errors_nm=errors,blind=blind,bounds_violations=violations,
                                training_resolved=all(v["status"]=="pass" for v in fits[key].values()))
    return dict(status="evaluated" if retained else "inconsistent_training",training_only=training_only,source=source,
                permission=permission,kind=kind,plan=plan,positions_mm=positions_mm,hypotheses=hypotheses,
                observations=observations,training=fits,predictions=predictions)


def example():
    """Arguments to augment with the frozen receiver_example best plan."""
    positions = dict(witness=dict(left=[[-2,0]]*2,right=[[2,0]]*2),
                     part=dict(edge=[[15,5],[15,5],[-15,5]],center=[[5,0],[5,0],[-5,0]]))
    hypotheses = {}
    for key,slope,blur in [("flat",0,True),("linear",.002,True),("radial",.002,True),
                           ("sharp",.002,False)]:
        radial = .0002 if key=="radial" else 0.
        hypotheses[key] = dict(fields={m:[1.,slope,.001,radial] for m in ("L","H")},
            meter=[1.,0.],gauge=[1.,0.],kernel_nm=[[-20,.25],[0,.5],[20,.25]] if blur else [[0,1.]])
    band = dict(channel="R",range_nm=[531.999,532.001],angle_deg=45,polarization="s")
    ref = dict(substrate_n=1.5,layers=[dict(n=2.,thickness_nm=900.)])
    spot = dict(edge=.75,center=.25)
    observations = [
        dict(band,id="reference",role="standard",stack=ref,limits=[.25,.26]),
        dict(id="gauge",role="witness",plate="witness",layers=[0,1],spot=dict(left=1.),
             channel="thickness_nm",limits=[121,121.4]),
        dict(band,id="coupon",role="witness",plate="witness",spot=dict(right=1.),limits=[.278,.279]),
        dict(band,id="leak",role="blind",plate="part",spot=spot,limits=[.40,.41]),
        dict(band,id="signal",role="blind",plate="part",spot=spot,channel="T",
             range_nm=[599.999,600.001],limits=[.90,.91]),
        dict(id="ammeter",role="blind",plate="part",spot=spot,channel="current_A",
             receiver="signal",limits=[.000462,.000466])]
    return dict(positions_mm=positions,hypotheses=hypotheses,observations=observations,
                source="synthetic coating carousel",permission="public example",kind="synthetic")


def forecast(*, audit, plate, channels, source):
    """Re-illuminate each retained map with joint position/spectrum/Jones bins."""
    if audit["status"]!="evaluated":
        return dict(status=audit["status"],predictions={})
    plan = audit["plan"]
    if (not channels or not source.strip() or plate not in plan["plates"]
            or plate in plan["witnesses"]):
        raise ValueError("identify product, beam source and channels")
    predictions = {}
    for key,item in audit["predictions"].items():
        sites = item["thickness_nm"][plate]
        results = predictions[key] = {}
        for name,channel in channels.items():
            if not name.strip() or set(channel)!={"bins","limits_A"} or not channel["bins"]:
                raise ValueError("supply named channels with bins and limits")
            bins = {}
            missing = []
            for entry in channel["bins"]:
                row = dict(entry)
                site = row.pop("site")
                power = row["incident_W"]
                low,high = row["responsivity_A_W"]
                if (not row["id"].strip() or row["id"] in bins or not site.strip()
                        or not all(map(_number,(power,low,high))) or power<=0 or not 0<=low<=high
                        or row["quantity"] not in ("r_analyzed","t_analyzed")):
                    raise ValueError("use distinct analyzed bins with physical power and responsivity")
                if site in sites:
                    stack = _stack(plan,plate,sites[site])
                    changes = item.get("layer_errors_nm",{}).get(plate,{}).get(site)
                    result = readout(stack,layer_errors_nm=changes,source=source,bins=[row],limits_A=[0,power*high])
                    v = result["bins"][0]
                    bounds = v["current_A"]
                    state = v["fraction"]["status"]
                else:
                    missing.append(power)
                    bounds,state = [0.,power*high],"unmapped"
                bins[row["id"]] = dict(site=site,current_A=bounds,status=state)
            total = [fsum(b["current_A"][i] for b in bins.values()) for i in (0,1)]
            results[name] = dict(_score(total,channel["limits_A"]),bins=bins,unmapped_W=fsum(missing))
    return dict(status="evaluated",source=source,plate=plate,channels=channels,predictions=predictions)


def probes(*, training, candidates, budget, cost_unit, max_states):
    """Maximize distinct separated hypothesis pairs, then minimize integer cost."""
    if training["status"]!="evaluated":
        return dict(status=training["status"])
    if training.get("training_only") is not True:
        raise ValueError("use a training-only audit")
    if (not candidates or not cost_unit.strip() or type(budget)!=int or budget<0
            or type(max_states)!=int or max_states<1):
        raise ValueError("supply quotes, nonnegative integer budget and positive search limit")
    plan = training["plan"]
    ids = {row["id"] for row in training["observations"]}
    predictions = training["predictions"]
    pairs = list(combinations(sorted(predictions),2))
    quotes = {}
    for row in candidates:
        spec = dict(row)
        key = spec["id"]
        cost = spec.pop("cost")
        error = spec.pop("halfwidth")
        channel = spec["channel"]
        fields = {"id","role","plate","spot","channel"}
        if channel=="thickness_nm":
            fields.add("layers")
        elif channel in ("R","T"):
            fields.update(("angle_deg","polarization","range_nm"))
        else:
            raise ValueError("use witness thickness or R/T")
        if (set(spec)!=fields or not key.strip() or key in ids or key in quotes
                or spec["role"]!="witness" or spec["plate"] not in plan["witnesses"]
                or type(cost)!=int or cost<0 or not _number(error) or error<0):
            raise ValueError("use new witness IDs and nonnegative costs and error bounds")
        windows = {}
        for name,item in predictions.items():
            h = training["hypotheses"][name]
            lo,hi = _observe(dict(spec,limits=[0,1]),plan,item["thickness_nm"],h,item.get("layer_errors_nm"))["prediction"]
            windows[name] = [lo-error,hi+error]
        separated = [i for i,(a,b) in enumerate(pairs)
                     if windows[a][1]<windows[b][0] or windows[b][1]<windows[a][0]]
        quotes[key] = dict(cost=cost,windows=windows,separated=separated)

    return _choose(quotes,pairs,cost_unit,budget,candidates,max_states)


def _choose(quotes,pairs,cost_unit,budget,candidates,max_states):
    names = sorted(quotes)
    # The union of individually affordable suffixes is an optimistic count.
    def bound(i,cost,covered):
        possible = set(covered)
        for name in names[i:]:
            q = quotes[name]
            if cost+q["cost"]<=budget:
                possible.update(q["separated"])
        return len(possible)

    todo = [(0,0,[],set())]
    visited = 0
    best = dict(cost=0,selected=[],separated=[])
    while todo and visited<max_states:
        i,cost,chosen,covered = todo.pop()
        visited += 1
        if (len(covered),-cost)>(len(best["separated"]),-best["cost"]):
            best = dict(cost=cost,selected=chosen,separated=sorted(covered))
        if i==len(names) or (bound(i,cost,covered),-cost)<=(len(best["separated"]),-best["cost"]):
            continue
        key = names[i]
        q = quotes[key]
        todo.append((i+1,cost,chosen,covered))
        extended = covered.union(q["separated"])
        if extended!=covered and cost+q["cost"]<=budget:
            todo.append((i+1,cost+q["cost"],chosen+[key],extended))
    count = len(best["separated"])
    upper = max([count]+[bound(i,c,s) for i,c,_,s in todo])
    return dict(status="partial" if todo else "optimal",visited=visited,pairs=[list(p) for p in pairs],
                quotes=quotes,best=best,separated_count=[count,upper],cost_unit=cost_unit,
                budget=budget,candidates=candidates)


def update(*, training, design, readings, source, permission):
    """Replay the chosen acquisition and retain the original training evidence."""
    if not source.strip() or not permission.strip() or not training["training_only"]:
        raise ValueError("identify the additional training data")
    chosen = design["best"]["selected"]
    if not chosen or set(readings)!=set(chosen):
        raise ValueError("supply one reading for each selected witness probe")
    replay = probes(training=training,candidates=design["candidates"],budget=design["budget"],
                    cost_unit=design["cost_unit"],max_states=design["visited"])
    if replay!=design:
        raise ValueError("acquisition does not replay against this training set")
    rows = list(training["observations"])
    for row in design["candidates"]:
        if row["id"] in readings:
            value = readings[row["id"]]
            if not _number(value):
                raise ValueError("finite meter reading required")
            d = row["halfwidth"]
            fields = {k:v for k,v in row.items() if k not in ("cost","halfwidth")}
            rows.append(dict(fields,limits=[value-d,value+d]))
    out = solve(**{k:training[k] for k in ("plan","positions_mm","hypotheses","source","kind","permission")},
                observations=rows,training_only=True)
    out["acquisitions"] = training.get("acquisitions",[])+[
        dict(source=source,permission=permission,readings=readings,design=design)]
    return out
