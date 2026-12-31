"""Finite shared chamber schedules with selective masks and linear rate drift."""
from itertools import combinations, product
from functools import lru_cache

from . import film_grid
from .finite_aperture import _number


def _evaluate(source, stack, thickness, plate):
    from .film_accept import readout
    ticks = {str(i):[d] for i,d in enumerate(thickness)}
    result = film_grid.solve(source=source,stack=stack,groups=list(ticks),max_boxes=1,
                             ticks_nm=ticks,bands=plate["bands"])
    if "receivers" in plate:
        receivers = plate["receivers"]
        if not receivers or any(not key.strip() for key in receivers):
            raise ValueError("name each receiver")
        layers = stack["layers"]+stack.get("back_layers",[])
        built = [dict(l,thickness_nm=d) for l,d in zip(layers,thickness)]
        n = len(stack["layers"])
        model = dict(stack,layers=built[:n])
        if len(layers)>n:
            model["back_layers"] = built[n:]
        result["receivers"] = {key:readout(model,**r) for key,r in receivers.items()}
    return result


def _has(report,status):
    return report["counts"][status] or any(r["status"]==status for r in report.get("receivers",{}).values())


def solve(*, source, plates, catalog, capacity, max_states, cost_unit, per_s,
          flip_s, flip_cost, change_s, change_cost, transitions, shared_faces=()):
    """Search no-idle runs. Each plate has two substrate-outward chains."""
    def nonnegative(x):
        return _number(x) and x >= 0

    if (not source.strip() or not cost_unit.strip() or not plates or not catalog
            or any(type(x)!=int or x<1 for x in (capacity,max_states))
            or not all(map(nonnegative,(per_s,flip_s,flip_cost,change_s,change_cost)))):
        raise ValueError("supply source, units, positive budgets and nonnegative times and charges")
    for key,m in catalog.items():
        if (not key.strip() or set(m)!={"layer","per_layer","per_nm","setup","rate_nm_s","drift_per_s"}
                or not all(nonnegative(m[k]) for k in ("per_layer","per_nm","setup","rate_nm_s"))
                or not m["rate_nm_s"] or not _number(m["drift_per_s"])):
            raise ValueError("use catalog layers with costs, positive rates and fractional drift")
    for a,row in transitions.items():
        for b,v in row.items():
            if (a not in catalog or b not in catalog or
                    v is not None and (set(v)!={"cost","time_s"} or not all(map(nonnegative,v.values())))):
                raise ValueError("use directed catalog transitions or null")

    names = list(plates)
    chains = []
    specs = []
    @lru_cache(None)
    def assess(i, thickness):
        return _evaluate(source,specs[i],thickness,plates[names[i]])

    # Link every run on two specified faces, including repeated identical layers.
    links = []
    for left,right in shared_faces:
        a,b = left
        c,d = right
        if (a==c or b not in ("front","back") or d not in ("front","back")
                or not plates[a][b] or plates[a][b]!=plates[c][d]):
            raise ValueError("shared faces need distinct plates and identical nonempty chains")
        links.append(((names.index(a),int(b=="back")),(names.index(c),int(d=="back"))))
    setup = set()
    for i,(name,p) in enumerate(plates.items()):
        if (not name.strip() or set(p)-{"receivers"}!={"substrate","front","back","bands","max_flips","deadline_s"}
                or {"layers","back_layers"} & p["substrate"].keys()
                or type(p["max_flips"])!=int or p["max_flips"]<0 or not nonnegative(p["deadline_s"])):
            raise ValueError("supply named plates with face chains, deadline and flip limit")
        n = len(p["front"])
        slots = p["front"]+p["back"]
        if not slots or any(k not in catalog or not nonnegative(d) or not d for k,d in slots):
            raise ValueError("use catalog material and positive nominal nm per slot")
        setup.update(k for k,d in slots)
        layers = [catalog[k]["layer"] for k,d in slots]
        stack = dict(p["substrate"],layers=layers[:n])
        if p["back"]:
            stack["back_layers"] = layers[n:]
        specs.append(stack)
        assess(i,tuple(d for k,d in slots))  # validate even unreachable stacks
        chains.append((list(range(n-1,-1,-1)),list(range(n,len(slots)))))
    fixed = sum(catalog[k]["setup"] for k in sorted(setup))

    def options(state):
        # State per plate = progress on each face, previous face, flips, actual nm.
        ready = {}
        for i,(front,back,last,flips,ds) in enumerate(state):
            p = plates[names[i]]
            for side,pos in enumerate((front,back)):
                turn = last is not None and last!=side
                if pos<len(chains[i][side]) and flips+turn<=p["max_flips"]:
                    j = chains[i][side][pos]
                    slot = (p["front"]+p["back"])[j]
                    ready.setdefault(tuple(slot),{}).setdefault(i,[]).append((i,side,j,turn))
        for slot,eligible in ready.items():
            for size in range(min(capacity,len(eligible)),0,-1):
                for selected in combinations(eligible.values(),size):
                    for group in product(*selected):
                        yield slot,group

    best = uncertain = failed = None
    visited = 0
    counts = dict(passed=0,failed=0,unresolved=0)
    initial = [(0,0,None,0,(None,)*(len(a)+len(b))) for a,b in chains]
    def children(state,path,time,cost):
        for (key,d),group in options(state):
            if links:
                active = {(i,side) for i,side,j,turn in group}
                if any((a in active)!=(b in active) for a,b in links):
                    yield None
                    continue
            material = catalog[key]
            prev = path[-1]["material"] if path else None
            switch = dict(time_s=0,cost=0)
            if prev is not None:
                default = switch if prev==key else dict(time_s=change_s,cost=change_cost)
                switch = transitions.get(prev,{}).get(key,default)
                if switch is None:
                    yield None
                    continue
            turns = sum(turn for i,side,j,turn in group)
            start = time+switch["time_s"]+turns*flip_s
            end = start+d/material["rate_nm_s"]
            if any(end>plates[names[i]]["deadline_s"] for i,side,j,turn in group):
                yield None
                continue
            drift = material["drift_per_s"]
            if 1+end*drift<=0:
                yield None
                continue
            actual = d*(1+drift*(start+end)/2)
            charge = (switch["cost"]+turns*flip_cost+(end-time)*per_s+
                      material["per_layer"]+material["per_nm"]*d)
            new = state.copy()
            targets = {}
            for i,side,j,turn in group:
                a,b,last,f,ds = state[i]
                new[i] = (a+(side==0),b+side,side,f+turn,ds[:j]+(actual,)+ds[j+1:])
                targets[names[i]] = dict(face=("front","back")[side],index=j,flip=turn)
            run = dict(material=key,targets=targets,start_s=start,end_s=end,nominal_nm=d,
                       actual_nm=actual,cost=charge)
            yield new,path+[run],end,cost+charge
    # Suspend sibling generation so an enormous mask set need not fit in RAM.
    pending = [(fixed,iter([(initial,[],0.,fixed)]))]
    while pending and visited<max_states:
        try:
            item = next(pending[-1][1])
        except StopIteration:
            pending.pop()
            continue
        visited += 1
        if item is None:
            continue
        state,path,time,cost = item
        if all(None not in s[-1] for s in state):
            reports = {names[i]:assess(i,s[-1]) for i,s in enumerate(state)}
            result = dict(cost=cost,finish_s=time,runs=path,checks=reports,
                          thickness_nm={names[i]:list(s[-1]) for i,s in enumerate(state)})
            if any(_has(r,"fail") for r in reports.values()):
                counts["failed"] += 1
                if failed is None or cost<failed["cost"]:
                    failed = result
            elif any(_has(r,"unresolved") for r in reports.values()):
                counts["unresolved"] += 1
                if uncertain is None or cost<uncertain["cost"]:
                    uncertain = result
            else:
                counts["passed"] += 1
                if best is None or cost<best["cost"]:
                    best = result
            continue
        pending.append((cost,children(state,path,time,cost)))
    lower = min([r["cost"] for r in (best,uncertain) if r]+[base for base,_ in pending],default=None)
    return dict(source=source,cost_unit=cost_unit,setup_cost=fixed,visited=visited,
                status="partial" if pending or uncertain else "classified",
                open_prefixes=len(pending),counts=counts,best=best,failed=failed,unresolved=uncertain,
                minimum_cost=[lower,best["cost"] if best else None])


def example():
    job = film_grid.route_example()
    catalog = {k:dict(v,rate_nm_s=10,drift_per_s=.001) for k,v in job["catalog"].items()}
    plate = dict(substrate=job["substrate"],front=[["H",60],["L",60]],back=[["L",60]],
                 bands=job["bands"],max_flips=2,deadline_s=35)
    return dict(source="synthetic shared chamber",plates=dict(part=plate,witness=dict(plate,back=[],
                substrate=dict(substrate_n=1.5))),catalog=catalog,capacity=2,max_states=500,
                cost_unit=job["cost_unit"],per_s=.1,flip_s=1,flip_cost=.25,
                change_s=2,change_cost=2,transitions={"H":{"L":None}})


def select(*, chamber, products, witnesses):
    """Choose whole recipes and synchronized witness runs within one state budget."""
    if not products or set(products)&set(witnesses) or "plates" in chamber or "shared_faces" in chamber:
        raise ValueError("separate products, face witnesses and chamber settings")
    choices = []
    total = 1
    for p in products.values():
        recipes = p["recipes"]
        if not recipes or any(not k.strip() or set(v)!={"front","back"} for k,v in recipes.items()):
            raise ValueError("use named two-face recipes")
        choices.append(recipes)
        total *= len(recipes)
    links = []
    for key,w in witnesses.items():
        part,face = w["track"]
        if part not in products or face not in ("front","back"):
            raise ValueError("track a product face")
        links.append([[part,face],[key,"front"]])
    budget = chamber["max_states"]
    if type(budget)!=int or budget<1:
        raise ValueError("positive state budget required")
    rows = []
    best = None
    lower = []
    visited = 0
    for labels in product(*choices):
        names = dict(zip(products,labels))
        plates = {}
        for k,p in products.items():
            base = p.copy()
            recipe = base.pop("recipes")[names[k]]
            plates[k] = dict(base,**recipe)
        for k,w in witnesses.items():
            spec = w.copy()
            part,face = spec.pop("track")
            plates[k] = dict(spec,front=plates[part][face],back=[])
        result = solve(**dict(chamber,max_states=budget-visited),plates=plates,shared_faces=links)
        visited += result["visited"]
        rows.append(dict(recipes=names,report=result))
        if result["minimum_cost"][0] is not None:
            lower.append(result["minimum_cost"][0])
        plan = result["best"]
        if plan and (best is None or plan["cost"]<best["cost"]):
            best = dict(plan,recipes=names,plates=plates,catalog=chamber["catalog"],
                        witnesses=witnesses,source=chamber["source"])
        if visited==budget:
            break
    missing = total-len(rows)
    if missing:
        lower.append(0.)  # all charges are nonnegative
    complete = not missing and all(r["report"]["status"]=="classified" for r in rows)
    return dict(status="classified" if complete else "partial",visited=visited,
                unvisited_combinations=missing,combinations=rows,best=best,
                cost_unit=chamber["cost_unit"],
                minimum_cost=[min(lower,default=None),best["cost"] if best else None])


def validate(*, plan, hypotheses, observations, source, kind):
    """Freeze schedule, screen candidate rate and meter errors, then score blind parts."""
    if not plan:
        return dict(status="no_passing_schedule")
    if not source.strip() or kind not in ("measured","synthetic") or not hypotheses:
        raise ValueError("identify readings and finite calibration hypotheses")
    plates = plan["plates"]
    witnesses = plan["witnesses"]
    materials = {run["material"] for run in plan["runs"]}
    ids = set()
    rows = {"standard":[],"witness":[],"blind":[]}
    for r in observations:
        role = r["role"]
        a,b = r["reading_nm"]
        if (not r["id"].strip() or r["id"] in ids or not _number(a) or not _number(b) or a>b
                or role not in rows):
            raise ValueError("use unique readings with ordered intervals and known roles")
        ids.add(r["id"])
        fields = set(r)-{"role","id","reading_nm"}
        if role=="standard":
            if fields!={"reference_nm"} or not _number(r["reference_nm"]) or r["reference_nm"]<0:
                raise ValueError("supply a known thickness reference")
        else:
            if (fields!={"plate","layers"} or r["plate"] not in plates
                    or (r["plate"] in witnesses)!=(role=="witness")):
                raise ValueError("only tracked witnesses can train, products stay blind")
            n = len(plan["thickness_nm"][r["plate"]])
            if (not r["layers"] or len(set(r["layers"]))!=len(r["layers"])
                    or any(type(i)!=int or not 0<=i<n for i in r["layers"])):
                raise ValueError("identify distinct layer indices")
        rows[role].append(r)
    if not all(rows.values()):
        raise ValueError("include standards, tracked witnesses and blind products")

    def read(r, thickness, h):
        truth = (r["reference_nm"] if r["role"]=="standard" else
                 sum(thickness[r["plate"]][i] for i in r["layers"]))
        prediction = truth*h["gain"]+h["offset_nm"]
        a,b = r["reading_nm"]
        return dict(predicted_nm=prediction,residual_nm=[prediction-b,prediction-a],
                    matches=a<=prediction<=b)

    training = {}
    retained = {}
    for key,h in hypotheses.items():
        if (not key.strip() or set(h)!={"gain","offset_nm","scale"}
                or not _number(h["gain"]) or h["gain"]<=0 or not _number(h["offset_nm"])
                or set(h["scale"])!=materials or any(not _number(x) or x<=0 for x in h["scale"].values())):
            raise ValueError("use positive meter gain and one scale per deposited material")
        thickness = {name:[None]*len(ds) for name,ds in plan["thickness_nm"].items()}
        for run in plan["runs"]:
            for name,target in run["targets"].items():
                thickness[name][target["index"]] = run["actual_nm"]*h["scale"][run["material"]]
        checks = {r["id"]:read(r,thickness,h) for r in rows["standard"]+rows["witness"]}
        training[key] = checks
        if all(x["matches"] for x in checks.values()):
            retained[key] = thickness

    predictions = {}
    for key,ds in retained.items():
        blind = {r["id"]:read(r,ds,hypotheses[key]) for r in rows["blind"]}
        optics = {}
        for name,p in plates.items():
            if name in witnesses:
                continue
            layers = [plan["catalog"][k]["layer"] for k,d in p["front"]+p["back"]]
            n = len(p["front"])
            stack = dict(p["substrate"],layers=layers[:n])
            if p["back"]:
                stack["back_layers"] = layers[n:]
            optics[name] = _evaluate(plan["source"],stack,ds[name],p)
        predictions[key] = dict(thickness_nm=ds,blind=blind,optics=optics,
                                all_blind_match=all(x["matches"] for x in blind.values()))
    return dict(status="evaluated" if retained else "inconsistent_training",
                source=source,kind=kind,observations=observations,hypotheses=hypotheses,
                training=training,predictions=predictions)


def selection_example():
    chamber = example()
    plates = chamber.pop("plates")
    part = plates["part"]
    witness = plates["witness"]
    for p in plates.values():
        del p["front"],p["back"]
    part["recipes"] = dict(pair=dict(front=[["H",60],["L",60]],back=[["L",60]]),
                           single=dict(front=[["L",90]],back=[["L",60]]))
    witness["track"] = ["part","front"]
    return dict(chamber=chamber,products=dict(part=part),witnesses=dict(witness=witness))


def receiver_example():
    job = selection_example()
    s = [[1,0],[0,0]]
    row = dict(id="pump",range_nm=[531.99,532.01],angle_deg=45,angle_range_deg=[44.99,45.01],
               polarization=s,analyzer=s,quantity="r_analyzed",incident_W=.001,
               responsivity_A_W=[.5,.5],max_fraction_width=.001,max_intervals=16)
    product_plate = job["products"]["part"]
    product_plate["receivers"] = dict(
        pump=dict(source="synthetic reflection",bins=[row],limits_A=[.00015,.001]),
        signal=dict(source="synthetic transmission",bins=[dict(row,id="signal",range_nm=[599.99,600.01],
                    quantity="t_analyzed")],limits_A=[.00045,.001]))
    return job
