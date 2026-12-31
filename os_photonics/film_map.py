"""Registered deposition maps, spectrometer calibration and held currents."""
from math import fsum, isclose

from .film_accept import check, readout
from .finite_aperture import _number


def _weights(values):
    if (not values or any(not _number(x) or x<=0 for x in values)
            or not isclose(fsum(values),1.,abs_tol=1e-12,rel_tol=0)):
        raise ValueError("positive weights must sum to one")


def _register(plan, positions, fields):
    # Each site is registered again after any flip or carrier change.
    if set(positions)!=set(plan["plates"]) or set(fields)!={r["material"] for r in plan["runs"]}:
        raise ValueError("register each plate and material")
    result = {}
    for plate,p in plan["plates"].items():
        slots = p["front"]+p["back"]
        sites = result[plate] = {}
        for name,points in positions[plate].items():
            if not name.strip() or len(points)!=len(slots):
                raise ValueError("one chamber point per deposited slot")
            ds = []
            for (material,_),point,d in zip(slots,points,plan["thickness_nm"][plate]):
                a,b,c,r = fields[material]
                x,y = point
                if not all(map(_number,(a,b,c,r,x,y))):
                    raise ValueError("finite chamber coefficients and positions required")
                thickness = d*(a+b*x+c*y+r*(x*x+y*y))
                if not _number(thickness) or thickness<=0:
                    raise ValueError("nonphysical local thickness")
                ds.append(thickness)
            sites[name] = ds
        if not sites:
            raise ValueError("empty map")
    return result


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


def _observe(row, plan, maps, h):
    channel = row["channel"]
    if row["role"]=="standard":
        samples = [(1.,row["stack"])]
    else:
        p = row["plate"]
        _weights(row["spot"].values())
        samples = [(w,_stack(plan,p,maps[p][s])) for s,w in row["spot"].items()]
    rows = []
    if channel=="current_A":
        receiver = plan["plates"][p]["receivers"][row["receiver"]]
        for w,stack in samples:
            rows.append((w,readout(stack,**receiver)["current_A"]))
        result = _score(_average(rows),row["limits"])
        result["design_status"] = _score(result["prediction"],receiver["limits_A"])["status"]
        return result
    if channel=="thickness_nm":
        indices = row["layers"]
        if not indices or len(set(indices))!=len(indices):
            raise ValueError("distinct layers required")
        for w,stack in samples:
            layers = stack["layers"]+stack.get("back_layers",[])
            if any(type(i)!=int or not 0<=i<len(layers) for i in indices):
                raise ValueError("invalid thickness slot")
            rows.append((w,[fsum(layers[i]["thickness_nm"] for i in indices)]*2))
    else:
        for offset,weight in h["kernel_nm"]:
            for w,stack in samples:
                band = [v+offset for v in row["range_nm"]]
                value = check(stack,id=row["id"],range_nm=band,quantity=channel,
                              polarization=row["polarization"],angle_deg=row["angle_deg"],
                              limits=[0.,1.])["outer"]
                rows.append((weight*w,value))
    gain,zero = h["gauge"] if channel=="thickness_nm" else h["meter"]
    return _score([gain*x+zero for x in _average(rows)],row["limits"])


def solve(*, plan, positions_mm, hypotheses, observations, source, kind, permission):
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
    if not held or {r["role"] for r in training}!={"standard","witness"}:
        raise ValueError("include reference, witness and independent product data")
    fits,retained = {},{}
    for key,h in hypotheses.items():
        if not key.strip() or set(h)!={"fields","meter","gauge","kernel_nm"}:
            raise ValueError("identify a complete hypothesis")
        for gain,zero in (h["meter"],h["gauge"]):
            if not _number(gain) or gain<=0 or not _number(zero):
                raise ValueError("positive gain and finite zero required")
        _weights([w for d,w in h["kernel_nm"]])
        if not all(_number(d) for d,w in h["kernel_nm"]):
            raise ValueError("finite spectral offsets required")
        maps = _register(plan,positions_mm,h["fields"])
        fits[key] = {r["id"]:_observe(r,plan,maps,h) for r in training}
        if all(v["status"]!="fail" for v in fits[key].values()):
            retained[key] = maps
    predictions = {}
    for key,maps in retained.items():
        blind = {r["id"]:_observe(r,plan,maps,hypotheses[key]) for r in held}
        violations = []
        for p,sites in maps.items():
            plate = plan["plates"][p]
            for site,ds in sites.items():
                for i,((m,_),d) in enumerate(zip(plate["front"]+plate["back"],ds)):
                    lo,hi = plan["catalog"][m]["layer"]["bounds_nm"]
                    if not lo<=d<=hi:
                        violations.append(dict(plate=p,site=site,index=i,actual_nm=d,bounds_nm=[lo,hi]))
        predictions[key] = dict(thickness_nm=maps,blind=blind,bounds_violations=violations,
                                training_resolved=all(v["status"]=="pass" for v in fits[key].values()))
    return dict(status="evaluated" if retained else "inconsistent_training",source=source,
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
                    result = readout(stack,source=source,bins=[row],limits_A=[0,power*high])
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
