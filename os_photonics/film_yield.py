"""Continuous spatial lot families with common spectrometer calibration."""
import json
from hashlib import sha256
from itertools import product, combinations
from math import prod

from . import film_area, film_drift, film_acquisition as raw, film_map as fm
from . import film_tensor_map as tensor
from .finite_aperture import _number


def _cells(pair, n):
    a,b = pair
    if not all(map(_number,pair)) or not 0<a<=b or type(n)!=int or n<=0:
        raise ValueError("positive ordered interval and subdivision count required")
    edges = [a]+[a+(b-a)*i/n for i in range(1,n)]+[b]
    return list(zip(edges,edges[1:]))


def _envelope(plan, sites, controls):
    # At a fixed chamber point each thickness is a convex combination
    # of the restricted controls. Bound each over the full footprint.
    a,da = fm._register(plan,sites,controls[0])
    for field in controls[1:]:
        b,db = fm._register(plan,sites,field)
        for p,spots in a.items():
            for s,ds in spots.items():
                for i,d in enumerate(ds):
                    offset = b[p][s][i]-d
                    lo,hi = da[p][s][i]
                    l,h = db[p][s][i]
                    da[p][s][i] = [min(lo,l+offset),max(hi,h+offset)]
    return a,da


def _reading(row,plan,maps,width):
    lo,hi = width
    # Three lobes with common offset magnitude. The central lobe stays fixed.
    ref = dict(meter=[1,0],gauge=[1,0],kernel_nm=[[0,1.]])
    def evaluate(a,b):
        return fm._observe(dict(row,range_nm=[a,b],limits=[0,1]),plan,
                           maps[0],ref,maps[1])["prediction"]
    if row["channel"] not in ("R","T"):
        return evaluate(0,1)
    a,b = row["range_nm"]
    return fm._average([(.25,evaluate(a-hi,b-lo)),(.5,evaluate(a,b)),
                        (.25,evaluate(a+lo,b+hi))])


def _fit(gain, pred, row):
    if isinstance(pred,dict):
        from .film_surface import scan_fit
        return scan_fit(gain,dict(row,scan=pred.get("scan",row["scan"])),pred["segments"])
    a,b = pred
    l,h = row["limits"]
    if row["channel"]=="thickness_nm":
        return gain if a<=h and b>=l else None
    x,y = film_drift.project(gain,row)
    if b>0:
        x = max(x,l/b)
    if a>0:
        y = min(y,h/a)
    if (b==0 and l>0) or h<0 or x>y:
        return None
    if isinstance(gain,dict):
        return film_drift.constrain(gain,row,[x,y])
    return [x,y]


def _scale(row,pred,gain):
    if isinstance(pred,dict):
        from .film_surface import project
        row = dict(row,scan=pred.get("scan",row["scan"]))
        return [project(gain,row,[p[i] for p in pred["segments"]])[i] for i in (0,1)]
    if row["channel"] in ("R","T"):
        return [p*g for p,g in zip(pred,film_drift.project(gain,row))]
    return pred


def _summary(boxes,units,missing):
    counts = []
    for b in boxes:
        states = b["decisions"]
        counts.append([sum(s=="pass" for s in states),sum(s!="fail" for s in states)+missing])
    n = len(units)+missing
    lo,hi = min(x for x,y in counts),max(y for x,y in counts)
    if "products" in boxes[0]:
        ratios = {}
        bounds = {}
        for u in units:
            key = u["id"]
            bounds[key] = {}
            for name in u.get("ratios",{}):
                ranges = [b["products"][key]["ratios"][name]["prediction"] for b in boxes]
                ratios.setdefault(key,{})[name] = (None if None in ranges else
                    [min(x for x,y in ranges),max(y for x,y in ranges)])
            for name in boxes[0]["products"][key]["metrics"]:
                intervals = [b["products"][key]["metrics"][name]["prediction"] for b in boxes]
                bounds[key][name] = [min(a for a,b in intervals),max(b for a,b in intervals)]
        return dict(count=[lo,hi],fraction=[lo/n,hi/n],total=n,missing=missing,
                    currents_A=bounds,ratios=ratios,coverage={k:v["coverage"] for k,v in boxes[0]["products"].items()})
    return dict(count=[lo,hi],fraction=[lo/n,hi/n],total=n,missing=missing,
                currents_A={u["id"]:[min(b["current_A"][i][0] for b in boxes),
                                     max(b["current_A"][i][1] for b in boxes)]
                            for i,u in enumerate(units)})


def _choose(boxes,units,quotes,budget,horizon=None,conditional=False,reading_cells=None,schedule=None):
    # Score only pairs whose entire boxes give opposite decisions.
    conflicts = []
    for a,b in combinations(range(len(boxes)),2):
        weight = sum(u["weight"] for u,x,y in zip(units,boxes[a]["decisions"],boxes[b]["decisions"])
                     if {x,y}=={"pass","fail"})
        if weight:
            conflicts.append((a,b,weight))
    if schedule and "parallel" in schedule:
        from .film_parallel import choose
        return choose(conflicts,boxes,quotes,budget,horizon,reading_cells,schedule)
    if reading_cells is not None:
        from .film_policy import calibrated
        return calibrated(conflicts,boxes,quotes,budget,horizon,reading_cells,_fit,schedule)
    if conditional:
        from .film_policy import conditional as plan_next
        return plan_next(conflicts,boxes,quotes,budget,horizon)
    if horizon is not None:
        return film_area.portfolio(conflicts,boxes,quotes,budget,horizon)
    scores = {}
    for key,(_,q) in quotes.items():
        if q["cost"]>budget:
            continue
        d = q["halfwidth"]
        windows = [b["probes"][key] for b in boxes]
        score = sum(w for a,b,w in conflicts if windows[a][1]+d<windows[b][0]-d
                    or windows[b][1]+d<windows[a][0]-d)
        scores[key] = score
    best = min(scores,key=lambda k:(-scores[k],quotes[k][1]["cost"],k),default=None)
    return dict(scores=scores,selected=best if best and scores[best]>0 else None,
                conflict_weight=sum(w for a,b,w in conflicts),remaining=budget)


def solve(*,lots,sites_csv,training_csv,units,missing,width_nm,width_cells,gain=None,
          divisions,budget,cost_unit,kind,source,permission,rounds=(),blind_csv=None,
          expected_registration=None,horizon=None,conditional=False,reading_cells=None,
          drift=None,expected_prediction=None,schedule=None,instruments=None):
    """Enclose registered unit counts. Replan one witness at a time."""
    frozen = dict(locals())
    for k in ("rounds","blind_csv","expected_registration"):
        del frozen[k]
    del frozen["expected_prediction"]
    if instruments is None:
        del frozen["instruments"]
    else:
        from . import film_surface
        if gain is not None or drift is not None or schedule is None or rounds or blind_csv is not None:
            raise ValueError("use instruments alone with schedule, then film_frozen.update")
        initial = film_surface.register(instruments)
    if schedule is None:
        del frozen["schedule"]
    else:
        if any(k in schedule for k in ("shifts","standards","audit_training","flexible","handover_s")) and "parallel" not in schedule:
            raise ValueError("shift, standard and reservation settings require parallel scheduling")
        if "parallel" in schedule and instruments is None:
            raise ValueError("parallel batches require frozen instruments")
        start,deadline = schedule["start_s"],schedule["deadline_s"]
        if (reading_cells is None or not all(map(_number,(start,deadline)))
                or not 0<=start<=deadline):
            raise ValueError("schedule needs calibrated planning and a valid time window")
    if drift is None:
        del frozen["drift"]
    else:
        if "surface" in drift:
            tensor.validate(drift["surface"])
        duration = drift["duration_s"]
        if not _number(duration) or duration<=0:
            raise ValueError("positive instrument duration required")
        _cells(drift["end_gain"],1)
    if horizon is None:
        del frozen["horizon"]
    if type(conditional)!=bool or conditional and horizon is None:
        raise ValueError("conditional selection needs a horizon")
    if reading_cells is None:
        del frozen["reading_cells"]
    elif not conditional or type(reading_cells)!=int or reading_cells<1:
        raise ValueError("reading cells require conditional planning and a positive count")
    if not conditional:
        del frozen["conditional"]
    digest = sha256(json.dumps(frozen,sort_keys=True,allow_nan=False).encode()).hexdigest()
    if expected_registration is not None and digest!=expected_registration:
        raise ValueError("registration changed")
    if (kind not in ("synthetic","measured") or not all(x.strip() for x in (source,permission,cost_unit))
            or type(missing)!=int or missing<0 or type(budget)!=int or budget<0 or not units
            or not lots or set(divisions)!={k for l in lots.values() for k in tensor.axes(l)}
            or any(not k.strip() or type(n)!=int or n<1 for k,n in divisions.items())
            or type(width_cells)!=int or width_cells<1 or width_cells*prod(divisions.values())>512):
        raise ValueError("supply provenance, budget and 1 to 512 cells")
    separate = instruments is not None and any("slit" in spec for spec in instruments.values())
    if separate:
        from .film_parallel import grid as slit_grid
        if width_nm is not None or width_cells!=1 or any("slit" not in spec for spec in instruments.values()):
            raise ValueError("set width_nm=null, width_cells=1 and register every instrument slit")
        widths = slit_grid(instruments,prod(divisions.values()),_cells)
    else:
        widths = _cells(width_nm,width_cells)
    if instruments is None:
        _cells(gain,1)
    sites = raw._positions(sites_csv,lots)
    train = raw._read(training_csv,raw._specs(lots,"training"))
    held = raw._specs(lots,"blind")
    used = set(train)
    if used.intersection(held):
        raise ValueError("overlapping registrations")
    used.update(held)
    quotes = {}
    for name,l in lots.items():
        plan = l["plan"]
        if {r["role"] for r in l["training"]}!={"standard","witness"}:
            raise ValueError("register standards and tracked witnesses in each lot")
        for q in l["candidates"]:
            key = q["id"]
            if (not key.strip() or key in quotes or (name,key) in used
                    or type(q["cost"])!=int or q["cost"]<0
                    or not _number(q["halfwidth"]) or q["halfwidth"]<0 or q["role"] not in ("standard","witness")):
                raise ValueError("invalid quote or reused registration")
            if schedule is not None:
                t,d = q.get("time_s"),q.get("duration_s")
                if not _number(t) or not _number(d) or not 0<d<=t:
                    raise ValueError("register completion and positive duration for every slot")
            quotes[key] = name,q
        for r in l["training"]+l["candidates"]+l["blind"]:
            role,ch = r["role"],r["channel"]
            if "refine" in r and "scan" not in r:
                raise ValueError("adaptive refinement requires a scan")
            if any(k in r for k in ("integrate_gain","scan","scan_halfwidth_nm")) and (instruments is None or ch not in ("R","T")):
                raise ValueError("gain integration requires instrument R/T")
            if ("skills" in r or "operator" in r) and (instruments is None or role=="blind"):
                raise ValueError("staff apply to frozen training or purchases")
            if instruments is not None:
                if ch in ("R","T"):
                    film_surface.setting(initial,r)
                    if separate:
                        slit = instruments[r["instrument"]]["slit"]
                        a,b = r["range_nm"]
                        if a>=b or a+slit["offset_nm"][0]<=slit["width_nm"][1]:
                            raise ValueError("require nonempty settings with positive shifted wavelengths")
                if r in l["training"] and r.get("time_s",0)>start:
                    raise ValueError("training must precede scheduled purchases")
            if ch in ("R","T") and drift is not None:
                if not _number(r.get("time_s")) or not 0<=r["time_s"]<=duration:
                    raise ValueError("register optical reading time within gain interval")
                if "surface" in drift:
                    tensor.blend(drift,r)
                if schedule and r in l["training"] and r["time_s"]>start:
                    raise ValueError("training must precede scheduled purchases")
            if ("limits" in r or not r["id"].strip() or role not in ("standard","witness","blind")
                    or (role!="standard" and (r["plate"] not in plan["plates"]
                        or (role=="witness")!=(r["plate"] in plan["witnesses"])))
                    or not (ch in ("R","T") or ch=="thickness_nm" and role!="standard"
                            or ch=="current_A" and role=="blind")):
                raise ValueError("only reference optics and tracked witnesses can train")
    if horizon is not None and (type(horizon)!=int or horizon<1):
        raise ValueError("positive portfolio horizon required")
    area = "metrics" in units[0]
    registrations = {}
    ids = set()
    for u in units:
        if (not u["id"].strip() or u["id"] in ids or u["plate"] in lots[u["lot"]]["plan"]["witnesses"]
                or not _number(u["weight"]) or u["weight"]<0):
            raise ValueError("unique products with nonnegative weights required")
        ids.add(u["id"])
        if ("metrics" in u)!=area:
            raise ValueError("use the same product format across lots")
        if area:
            registrations[u["id"]] = film_area.register(u,lots[u["lot"]]["plan"])
        else:
            fm._score([0,0],u["limits_A"])
    cache = {}
    def read(name,row,box):
        if "scan" in row:
            fixed = {k:v for k,v in row.items() if k not in ("scan","scan_halfwidth_nm")}
            if "refine" in row:
                return film_surface.adaptive_scan(row,lambda band:read(name,dict(fixed,range_nm=band),box))
            return dict(segments=[read(name,dict(fixed,range_nm=band),box)
                                  for band in film_surface.scan_bands(row)])
        span = tuple(box["axes"][k] for k in tensor.axes(lots[name]))
        width = None
        if row["channel"] in ("R","T"):
            if separate:
                slit = box["slits"][row["instrument"]]
                width = slit["width_nm"]
                a,b = row["range_nm"]
                l,h = slit["offset_nm"]
                row = dict(row,range_nm=[a+l,b+h])
            else:
                width = box["width_nm"]
        ident = row if row["channel"]!="current_A" else {k:row[k] for k in ("plate","spot","receiver")}
        key = name,None if row["role"]=="standard" else span,width,json.dumps(ident,sort_keys=True)
        if key not in cache:
            l = lots[name]
            fine = row["channel"]=="current_A" or row.get("resolve_process",False)
            maps = cache.get((name,span,fine))
            if maps is None:
                maps = cache[name,span,fine] = tensor.maps(l,sites[name],span,fine,_envelope)
            bands = _cells(width,16) if row["role"]=="standard" else [width or (0,0)]
            values = [_reading(row,l["plan"],m,w) for m in maps for w in bands]
            cache[key] = [min(v[0] for v in values),max(v[1] for v in values)]
        return cache[key]

    def measure(u,box):
        name,key = u["lot"],u["id"]
        lot = lots[name]
        span = tuple(box["axes"][k] for k in tensor.axes(lot))
        index = ("area",key,span,"product",0)
        if index not in cache:
            registration = registrations[key]
            points = dict(sites[name])
            points[u["plate"]] = {k:v for k,v in registration[0].items() if u["covered"][int(k)]}
            # A fully unregistered plate contributes only the passive interval.
            maps = (tensor.maps(lot,points,span,True,_envelope)
                    if points[u["plate"]] else [({}, {})])
            cache[index] = film_area.evaluate(u,lot["plan"],registration,maps)
        return cache[index]

    boxes = []
    grid = [[(i/n,(i+1)/n) for i in range(n)] for n in divisions.values()]
    for width,*ranges in product(widths,*grid):
        b = dict(axes=dict(zip(divisions,ranges)),width_nm=width,gain=list(gain) if instruments is None else initial)
        if separate:
            b["slits"] = b.pop("width_nm")
        if drift is not None:
            x,y = gain
            u,v = drift["end_gain"]
            b["gain"] = dict(duration_s=duration,vertices=[[x,u],[y,u],[y,v],[x,v]])
            if "surface" in drift:
                b["gain"]["surface"] = drift["surface"]
        for (name,key),r in train.items():
            b["gain"] = _fit(b["gain"],read(name,r,b),r)
            if b["gain"] is None:
                break
        else:
            if area:
                b["products"] = {u["id"]:measure(u,b) for u in units}
                b["decisions"] = [v["status"] for v in b["products"].values()]
                boxes.append(b)
                continue
            b["current_A"] = [read(u["lot"],dict(u,role="blind",channel="current_A"),b) for u in units]
            b["decisions"] = [fm._score(v,u["limits_A"])["status"] for u,v in zip(units,b["current_A"])]
            boxes.append(b)
    if instruments is not None:
        from .film_frozen import freeze
        for b in boxes:
            b["unscaled"] = {k:read(name,q,b) for k,(name,q) in quotes.items()}
            b["targets"] = {name:{r["id"]:read(name,r,b) for r in lot["blind"]}
                            for name,lot in lots.items()}
        archive = freeze(frozen,boxes)
        if expected_prediction is not None and archive["prediction_sha256"]!=expected_prediction:
            raise ValueError("frozen prediction changed")
        return archive
    history = []
    for reading in [*rounds,None]:
        if not boxes:
            if reading is not None:
                raise ValueError("no feasible training for followup")
            break
        for b in boxes:
            if reading_cells is not None:
                b["unscaled"] = {k:read(name,q,b) for k,(name,q) in quotes.items()}
            b["probes"] = {k:_scale(q,read(name,q,b),b["gain"]) for k,(name,q) in quotes.items()}
        design = _choose(boxes,units,quotes,budget,horizon,conditional,reading_cells,schedule)
        history.append(dict(design=design,retained=len(boxes),bounds=_summary(boxes,units,missing)))
        if reading is None:
            break
        key = design["selected"]
        if not key:
            raise ValueError("no additional purchase selected")
        name,q = quotes.pop(key)
        r = raw._read(reading,{(name,key):q})[name,key]
        history[-1].update(raw=reading,overrun=(r["limits"][1]-r["limits"][0])/2>q["halfwidth"])
        if schedule is not None:
            schedule = dict(schedule,start_s=q["time_s"])
        budget -= q["cost"]
        for b in boxes:
            b["gain"] = _fit(b["gain"],read(name,q,b),r)
        boxes = [b for b in boxes if b["gain"] is not None]
    # Bind the actual purchases and all predicted holdouts before parsing targets.
    for b in boxes:
        predictions = b["forecast"] = {}
        for (name,key),r in held.items():
            predictions.setdefault(name,{})[key] = _scale(r,read(name,r,b),b["gain"])
    manifest = dict(registration=digest,rounds=rounds,boxes=boxes,model="film_yield/2")
    prediction = sha256(json.dumps(manifest,sort_keys=True,allow_nan=False).encode()).hexdigest()
    if expected_prediction is not None and prediction!=expected_prediction:
        raise ValueError("frozen prediction changed")
    if blind_csv is not None:
        if (kind=="measured" or schedule is not None) and (expected_prediction is None or not boxes):
            raise ValueError("freeze a feasible forecast before opening holdout")
        audit = raw._read(blind_csv,held)
        for b in boxes:
            trial = b["gain"]
            for (name,key),r in audit.items():
                b.setdefault("blind",{}).setdefault(name,{})[key] = fm._score(
                    b["forecast"][name][key],r["limits"])
                # Independent diagnostic only. Never condition future purchases
                # or acceptance on the check set.
                if trial is not None and schedule is not None:
                    if r["channel"]=="current_A":
                        if b["blind"][name][key]["status"]=="fail":
                            trial = None
                    else:
                        trial = _fit(trial,read(name,held[name,key],b),r)
            if schedule is not None and audit:
                b["joint_holdout"] = "excluded" if trial is None else "not_excluded"
    return dict(prediction_sha256=prediction,registration=digest,kind=kind,source=source,permission=permission,
                status="outer_cover" if boxes else "inconsistent_training",
                history=history,boxes=boxes,bounds=_summary(boxes,units,missing) if boxes else None)


def example(plan):
    args = raw.example(plan)
    del args["max_states"],args["followup_csv"]
    units = []
    for name,l in args["lots"].items():
        h = l.pop("hypotheses")
        l.update(axis=name,fields=[h[k]["fields"] for k in ("linearlinear","radialradial")])
        for field in l["fields"][1].values():
            field[3] = .00032
        l["training"].append(dict(l["training"][0],id="flat",angle_deg=0,stack=dict(substrate_n=1.5,layers=[])))
        args["training_csv"] += f"\n{name},flat,R,4100,1,100100,1,100,1"
        l["candidates"] = [dict(id="scan"+name,role="witness",plate="witness",spot=dict(outer=1.),
            channel="thickness_nm",layers=[0,1],halfwidth=.1,cost=3 if name=="A" else 4)]
        units.append(dict(id=name,lot=name,plate="part",spot=dict(edge=.75,center=.25),
                          receiver="signal",weight=2 if name=="A" else 1,limits_A=[.000460,.0005]))
    rounds = [raw._READINGS+"\nA,scanA,thickness_nm,124.6,.09,,,,",
              raw._READINGS+"\nB,scanB,thickness_nm,130.2,.09,,,,"]
    return dict(args,rounds=rounds,units=units,missing=1,width_nm=[10,30],width_cells=8,
                gain=[.98,1.02],divisions=dict(A=8,B=8))
