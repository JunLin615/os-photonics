"""Local registered raw counts, cross-lot acquisition and blind transfer."""
import csv
import json
from hashlib import sha256
from io import StringIO
from itertools import product, combinations

from . import film_map
from .finite_aperture import _number

_READINGS = "lot,id,channel,value,error,reference,reference_error,dark,dark_error"
_SITES = "lot,plate,site,slot,x_mm,y_mm,dx_mm,dy_mm"


def _rows(raw, header):
    reader = csv.reader(StringIO(raw,newline=""),strict=True)
    if next(reader,None)!=header.split(","):
        raise ValueError("unexpected registration columns")
    for row in reader:
        if len(row)!=len(header.split(",")) or any(s!=s.strip() for s in row):
            raise ValueError("invalid or padded columns")
        yield row


def _interval(v,e):
    v,e = float(v),float(e)
    if not all(map(_number,(v,e,v-e,v+e))) or e<0:
        raise ValueError("finite reading and absolute error required")
    return v-e,v+e


def _limits(channel,v,e,ref,re,dark,de):
    sample = _interval(v,e)
    if channel in ("thickness_nm","current_A"):
        if any((ref,re,dark,de)):
            raise ValueError("direct SI or nm readings require empty count columns")
        return list(sample)
    reference,background = _interval(ref,re),_interval(dark,de)
    if reference[0]<=background[1]:
        raise ValueError("reference must resolve above dark")
    # A common dark enters both differences. Each coordinate is monotone
    # or constant with the others fixed, so extrema occur at vertices.
    values = [(s-d)/(r-d) for s,r,d in product(sample,reference,background)]
    if not all(map(_number,values)):
        raise ValueError("unbounded ratio")
    return [min(values),max(values)]


def _read(raw,specs):
    found = {}
    for lot,key,channel,*args in _rows(raw,_READINGS):
        name = lot,key
        if name not in specs or name in found or channel!=specs[name]["channel"]:
            raise ValueError("unregistered, duplicate or mismatched reading")
        found[name] = dict(specs[name],limits=_limits(channel,*args))
    if found.keys()!=specs.keys():
        raise ValueError("missing registered readings")
    return found


def _positions(raw,lots):
    positions = {lot:{} for lot in lots}
    for lot,p,s,i,*args in _rows(raw,_SITES):
        if lot not in lots or not s or p not in lots[lot]["plan"]["plates"]:
            raise ValueError("unknown registration")
        n = len(lots[lot]["plan"]["thickness_nm"][p])
        points = positions[lot].setdefault(p,{}).setdefault(s,[None]*n)
        j = int(i)
        if not 0<=j<n or points[j] is not None:
            raise ValueError("bad deposition slot")
        points[j] = list(map(float,args))
    if any(None in pts for ps in positions.values() for sites in ps.values() for pts in sites.values()):
        raise ValueError("incomplete chamber registration")
    return positions


def _specs(lots,stage):
    specs = {}
    for lot,record in lots.items():
        for row in record[stage]:
            name = lot,row["id"]
            if name in specs or (row["role"]=="blind")!=(stage=="blind") or "limits" in row:
                raise ValueError("register distinct conditions without readings by stage")
            specs[name] = row
    return specs


def solve(*,lots,sites_csv,training_csv,budget,cost_unit,max_states,source,permission,kind,
          followup_csv=None,blind_csv=None,expected_registration=None):
    """Rebuild joint selection from training only before opening optional later stages."""
    if not lots or not all(k.strip() for k in lots):
        raise ValueError("identify lots")
    keys = set(next(iter(lots.values()))["hypotheses"])
    if any(set(l["hypotheses"])!=keys for l in lots.values()):
        raise ValueError("same joint scenario IDs required across lots")
    if type(budget)!=int or budget<0 or type(max_states)!=int or max_states<1 or not cost_unit.strip():
        raise ValueError("invalid search budget")
    frozen = dict(lots=lots,sites_csv=sites_csv,training_csv=training_csv,budget=budget,
                  cost_unit=cost_unit,max_states=max_states,source=source,permission=permission,kind=kind)
    digest = sha256(json.dumps(frozen,sort_keys=True,allow_nan=False).encode()).hexdigest()
    if expected_registration is not None and digest!=expected_registration:
        raise ValueError("training or acquisition registration changed")
    sites = _positions(sites_csv,lots)
    train = _read(training_csv,_specs(lots,"training"))
    provenance = dict(source=source,permission=permission,kind=kind)
    raw = dict(training=training_csv,sites=sites_csv)

    def evaluate(rows,held=False):
        audits = {}
        for lot,l in lots.items():
            audits[lot] = film_map.solve(plan=l["plan"],positions_mm=sites[lot],
                hypotheses=l["hypotheses"],observations=[r for (k,_),r in rows.items() if k==lot],
                training_only=not held,**provenance)
        retained = sorted(keys.intersection(*(set(a["predictions"]) for a in audits.values())))
        return audits,retained

    audits,before = evaluate(train)
    result = dict(registration=digest,training=audits,before=before,raw=raw,**provenance)
    if before:
        pairs = list(combinations(before,2))
        quotes,options = {},{}
        for lot,l in lots.items():
            if not l["candidates"]:
                continue
            local = film_map.probes(training=audits[lot],candidates=l["candidates"],
                                    cost_unit=cost_unit,budget=budget,max_states=1)
            for row in l["candidates"]:
                key = row["id"]
                if key in quotes:
                    raise ValueError("quote IDs must be globally unique")
                options[key] = dict(lot=lot,probe=row)
                windows = {k:local["quotes"][key]["windows"][k] for k in before}
                separated = [i for i,(a,b) in enumerate(pairs)
                             if windows[a][1]<windows[b][0] or windows[b][1]<windows[a][0]]
                quotes[key] = dict(windows=windows,cost=row["cost"],separated=separated)
        design = film_map._choose(quotes,pairs,cost_unit,budget,options,max_states)
        result["design"] = design
        if followup_csv is not None:
            raw["followup"] = followup_csv
            requested = {}
            for key in design["best"]["selected"]:
                option = options[key]
                requested[option["lot"],key] = {k:v for k,v in option["probe"].items()
                                                if k not in ("cost","halfwidth")}
            if not requested:
                raise ValueError("no requested follow-up")
            extra = _read(followup_csv,requested)
            train.update(extra)
            result["quote_overruns"] = [k for (_,k),r in extra.items()
                if (r["limits"][1]-r["limits"][0])/2>options[k]["probe"]["halfwidth"]]
        if blind_csv is not None:
            raw["blind"] = blind_csv
            blind = _read(blind_csv,_specs(lots,"blind"))
            if train.keys() & blind.keys():
                raise ValueError("blind registration reused")
            train.update(blind)
        if blind_csv is not None or followup_csv is not None:
            audits,before = evaluate(train,blind_csv is not None)
    elif followup_csv is not None or blind_csv is not None:
        raise ValueError("inconsistent initial training, cannot open later stages")
    result.update(observations=list(dict(lot=l,reading=r) for (l,_),r in train.items()),
        status="evaluated" if before else "inconsistent_training",after=before,
        sha256={k:sha256(v.encode()).hexdigest() for k,v in raw.items()},
        predictions={k:{l:a["predictions"][k] for l,a in audits.items()} for k in before},
        final_fits={l:a["training"] for l,a in audits.items()})
    return result


def example(plan):
    lots = {}
    sites,training,followup,blind = [_SITES],[_READINGS],[_READINGS],[_READINGS]
    for i,lot in enumerate(("A","B")):
        data = film_map.example()
        data["positions_mm"]["witness"]["outer"] = [[12,0]]*2
        for plate,spots in data["positions_mm"].items():
            for spot,points in spots.items():
                for j,(x,y) in enumerate(points):
                    sites.append(f"{lot},{plate},{spot},{j},{x},{y},0.01,0.01")
        scenarios = {"".join(pair):dict(data["hypotheses"][pair[i]],slit_error=[.001,.0001,.00001])
                     for pair in product(("linear","radial"),repeat=2)}
        rows = [{k:v for k,v in r.items() if k!="limits"} for r in data["observations"]]
        candidate = dict(id="scan"+lot,role="witness",plate="witness",spot=dict(outer=1.),
                         channel="T",polarization="p",angle_deg=30,range_nm=[599.99,600.01],
                         halfwidth=.001,cost=3+i)
        lots[lot] = dict(plan=plan,training=rows[:3],blind=rows[3:],hypotheses=scenarios,
                         candidates=[candidate])
        training.extend([f"{lot},reference,R,25600,490,100100,1,100,1",
                         f"{lot},gauge,thickness_nm,121.2,.2,,,,",
                         f"{lot},coupon,R,27950,45,100100,1,100,1"])
        followup.append(f"{lot},scan{lot},T,{89750 if i==0 else 89100},95,100100,1,100,1")
        blind.extend([f"{lot},leak,R,40600,490,100100,1,100,1",
                      f"{lot},signal,T,90600,490,100100,1,100,1",
                      f"{lot},ammeter,current_A,.000464,.000002,,,,"])
    return dict(lots=lots,sites_csv="\n".join(sites),training_csv="\n".join(training),
                followup_csv="\n".join(followup),blind_csv="\n".join(blind),
                budget=7,cost_unit="synthetic credits",max_states=100,source="synthetic lots",
                permission="public example",kind="synthetic")
