"""Shared polynomial dark drift over independent deposition process boxes."""
from fractions import Fraction
from math import isfinite


def _number(x):
    if type(x) not in (float, int) or not isfinite(x):
        raise ValueError("supply finite meter data")
    return Fraction(x)


def _pair(v):
    a, b = map(_number, v)
    if a > b:
        raise ValueError("supply ordered calibration limits")
    return a, b


def _valid(meter,row):
    t = _number(row["time_s"])
    if "valid_s" not in meter:
        return True
    lo,hi = _pair(meter["valid_s"])
    return lo<=t<=hi


def check_windows(meters,lots,repeats,standards):
    """Check all acquisitions before screening any material hypothesis."""
    by_id = {m["id"]:m for m in meters}
    def check(meter,row):
        if not _valid(meter,row):
            raise ValueError(f'{meter["id"]} acquisition outside valid_s at {row["time_s"]} s')
    for meter in meters:
        for ref in meter["references"]:
            check(meter,ref)
    ids = set()
    for standard in standards:
        lo,hi = _pair(standard["fraction"])
        certified = standard.get("certified") is True
        fields = {"id","source","fraction","readings"}
        if (set(standard)!=(fields|{"certified"} if certified else fields)
                or not all(isinstance(standard[k],str) and standard[k].strip() for k in ("id","source"))
                or standard["id"] in ids or not 0<=lo<=hi<=1
                or len({r["instrument"] for r in standard["readings"]})<(1 if certified else 2)):
            raise ValueError("name distinct sourced transfer standards with sufficient observations")
        ids.add(standard["id"])
        for row in standard["readings"]:
            if set(row)!={"instrument","time_s","counts","error_counts"} or row["instrument"] not in by_id:
                raise ValueError("give timed counts from a shared instrument")
            check(by_id[row["instrument"]],row)
            _strip(row,standard["fraction"])
    for lot in lots:
        for name,row in lot["readings"].items():
            if "time_s" in row:
                for sample in [row]+repeats.get((lot["id"],name),[]):
                    check(by_id[sample["instrument"]],sample)


class _Window(dict):
    """An exact interval with no midpoint rounding."""


def count_queries(queries,windows,lots,rows,meters,mixture):
    by_id = {m["id"]:m for m in meters}
    ids = {lot["id"] for lot in lots}
    if not isinstance(queries,list) or not queries:
        raise ValueError("supply a nonempty list of queries")
    for q in queries:
        if (not isinstance(q,dict) or set(q)!={"lot","row","instrument","time_s"}
                or q["lot"] not in ids or q["row"] not in rows or q["instrument"] not in by_id):
            raise ValueError("use a declared lot, measurement row, shared instrument and time_s")
        _number(q["time_s"])
    if windows is None:
        return
    if not isinstance(windows,list) or len(windows)!=len(queries) or all(w is None for w in windows):
        raise ValueError("align windows to queries and constrain at least one expected count")
    for q,w in zip(queries,windows):
        if w is not None:
            if not isinstance(w,list) or not _valid(by_id[q["instrument"]],q):
                raise ValueError("constrain expected counts only inside valid_s with [low,high]")
            _pair(w)
            if mixture:
                mixture.at(_number(q["time_s"]))


def ticket_options(ticket):
    from .process_table import _digest
    data = ticket["data"]
    if (ticket["sha256"]!=_digest(data) or not data["options"]
            or any(type(o["cost"]) is not int or o["cost"]<=0 for o in data["options"])
            or sum(o["cost"] for o in data["options"])>data["budget"]):
        raise ValueError("invalid repeat ticket")
    return data["options"]


def round_budget(ledger):
    budget = ledger["budget"]
    if type(budget) is not int or budget<0 or not isinstance(ledger["rounds"],list) or not ledger["rounds"]:
        raise ValueError("provide a nonnegative integer budget and acquired rounds")
    names = set()
    remaining = budget
    for item in ledger["rounds"]:
        if (not isinstance(item,dict) or not isinstance(item.get("id"),str)
                or not item["id"].strip() or item["id"] in names):
            raise ValueError("give each round a distinct id")
        fields = set(item)-{"id","source","kind"}
        if fields=={"ticket","counts"}:
            cost = sum(o["cost"] for o in ticket_options(item["ticket"]))
        elif fields=={"cost","queries","windows"}:
            cost = item["cost"]
        else:
            raise ValueError("give windows and cost or a ticket and raw counts")
        if type(cost) is not int or cost<=0:
            raise ValueError("give each round a positive integer cost")
        names.add(item["id"])
        remaining -= cost
    if remaining<0:
        raise ValueError("rounds exceed the repeat budget")
    return remaining


def add_recheck(request,lots,repeats,rows,meters,mixture):
    if isinstance(request,dict) and set(request)=={"budget","rounds"}:
        round_budget(request)
        for item in request["rounds"]:
            if "ticket" not in item:
                add_recheck({k:v for k,v in item.items() if k not in ("id","cost")},
                            lots,repeats,rows,meters,mixture)
                continue
            from .process_protocol import queries
            options = ticket_options(item["ticket"])
            counts = item["counts"]
            if (not isinstance(counts,dict) or set(counts)!={o["id"] for o in options}
                    or item.get("kind") not in ("synthetic","measured")
                    or not isinstance(item.get("source"),str) or not item["source"].strip()):
                raise ValueError("source each ticket and supply all selected counts")
            checks = queries(options,request["budget"],meters,lots,rows,post=True)
            by_id = {lot["id"]:lot["readings"] for lot in lots}
            instruments = {m["id"]:m for m in meters}
            for opt,q in zip(options,checks,strict=True):
                meter,t = q["instrument"],q["time_s"]
                if not _valid(instruments[meter],q):
                    raise ValueError("ticket outside valid_s")
                if mixture:
                    mixture.at(_number(t))
                value = counts[opt["id"]]
                _number(value)
                sample = dict(instrument=meter,time_s=t,counts=value,error_counts=opt["error_counts"])
                lot,row = q["lot"],q["row"]
                if row in by_id[lot]:
                    repeats.setdefault((lot,row),[]).append(sample)
                else:
                    by_id[lot][row] = sample
        return
    if (not isinstance(request,dict) or set(request)!={"source","kind","queries","windows"}
            or request["kind"] not in ("synthetic","measured")
            or not isinstance(request["source"],str) or not request["source"].strip()
            or request["windows"] is None):
        raise ValueError("cite recheck source, kind, queries and expected count windows")
    count_queries(request["queries"],request["windows"],lots,rows,meters,mixture)
    readings = {lot["id"]:lot["readings"] for lot in lots}
    for q,w in zip(request["queries"],request["windows"]):
        if w is None:
            continue
        sample = _Window(instrument=q["instrument"],time_s=q["time_s"],_window=w)
        lot,row = q["lot"],q["row"]
        if row in readings[lot]:
            repeats.setdefault((lot,row),[]).append(sample)
        else:
            readings[lot][row] = sample


def _strip(row, span):
    if isinstance(row,_Window):
        return (*_pair(row["_window"]),_number(row["time_s"]),_pair(span))
    t, c, e = map(_number, (row["time_s"], row["counts"], row["error_counts"]))
    if e < 0:
        raise ValueError("negative count error")
    return c-e, c+e, t, _pair(span)


def _clip(poly, a, b, c):
    """Intersect (gain, rate) polygon with a*g+b*r <= c, allowing points."""
    out = []
    x, y = poly[-1]
    d = a*x+b*y-c
    for u, v in poly:
        f = a*u+b*v-c
        if d*f < 0:
            s = d/(d-f)
            out.append((x+s*(u-x), y+s*(v-y)))
        if f <= 0:
            out.append((u, v))
        x, y, d = u, v, f
    return out


def _point(bounds, planes):
    """Incremental 3-D feasibility. A violated cut must meet its boundary."""
    point = [pair[0] for pair in bounds]
    prior = []
    for normal, limit in planes:
        if sum(a*x for a,x in zip(normal,point))>limit:
            if not any(normal):
                return None
            # Solve the active equality for coordinate k. Project previous
            # constraints and both bounds on k into the other two axes.
            k = next(i for i,a in enumerate(normal) if a)
            i,j = [u for u in range(3) if u!=k]
            (a,b),(c,d) = bounds[i],bounds[j]
            poly = [(a,c),(a,d),(b,d),(b,c)]
            axis = [int(u==k) for u in range(3)]
            cuts = [(axis,bounds[k][1]),([-x for x in axis],-bounds[k][0])]
            for n,h in cuts+prior:
                scale = n[k]/normal[k]
                poly = _clip(poly,n[i]-scale*normal[i],n[j]-scale*normal[j],h-scale*limit)
                if not poly:
                    return None
            point[i],point[j] = poly[0]
            point[k] = (limit-normal[i]*point[i]-normal[j]*point[j])/normal[k]
        prior.append((normal,limit))
    return point


def _project(meter, observations, inner, replicated=()):
    g, h = _pair(meter["gain_counts"])
    r, s = _pair(meter["drift_counts_s"])
    if g <= 0:
        raise ValueError("shared gain must be positive")
    strips = [(*_pair(meter["dark_counts"]), Fraction(0), (Fraction(0), Fraction(0)))]
    for row in meter["references"]:
        p = row["power"]
        if not 0 <= _number(p) <= 1:
            raise ValueError("invalid standard power fraction")
        strips.append(_strip(row, (p, p)))
    strips.extend(observations)
    # Each lower bound for the offset must lie below every upper bound.
    def constraints():
        # Replicates share an unknown fraction. Eliminate that fraction
        # within each meter before relaxing the whole optical box.
        for group in replicated:
            for low, _, t, _ in group:
                for _, high, u, _ in group:
                    yield (Fraction(0),u-t,u*u-t*t),high-low
        for low, _, t, x in strips:
            for _, high, u, y in strips:
                a = y[1 if inner else 0]-x[0 if inner else 1]
                yield (a,u-t,u*u-t*t),high-low

    extra = {}
    quadratic = 0
    if "quadratic_counts_s2" in meter:
        bounds = [(g,h),(r,s),_pair(meter["quadratic_counts_s2"])]
        point = _point(bounds,constraints())
        if point is None:
            return None
        gain,rate,quadratic = point
        extra["quadratic_counts_s2"] = float(quadratic)
    else:
        poly = [(g,r), (g,s), (h,s), (h,r)]
        for (a,b,_),c in constraints():
            poly = _clip(poly,a,b,c)
            if not poly:
                return None
        gain, rate = poly[0]
    offset = max(low-t*rate-t*t*quadratic-x[0 if inner else 1]*gain for low, _, t, x in strips)
    return dict(id=meter["id"], gain_counts=float(gain), drift_counts_s=float(rate),
                dark_counts=float(offset),**extra)


class LPBudget:
    """Charge tableau sizes and pivots across one entire process study."""
    def __init__(self, limits):
        if (not isinstance(limits,dict) or not limits or
                set(limits)-{"max_cells","max_total_cells","max_pivots","max_solves",
                             "max_bits","max_table_bytes","max_sparse_entries","max_workspace_bytes"} or
                any(type(v) is not int or v<1 for v in limits.values())):
            raise ValueError("supply positive integer LP limits")
        self.limits = limits
        self.used = dict(cells=0,total_cells=0,pivots=0,solves=0,bits=0,table_bytes=0,
                         sparse_entries=0,workspace_bytes=0)

    def _charge(self,key,value):
        name = "max_"+key
        if name in self.limits and value>self.limits[name]:
            raise ValueError(f"LP {key} {value} exceeds {name} {self.limits[name]}")
        self.used[key] = value

    def solve(self,constraints,n,objective):
        m = len(constraints)
        objective = objective or {}
        entries = m+sum(len(a) for a,b in constraints)+len(objective)
        self._charge("sparse_entries",max(entries,self.used["sparse_entries"]))
        self._objective = len(objective)
        self._input_width = 1
        def measure(value):
            self._input_width = max(self._input_width,value.numerator.bit_length(),value.denominator.bit_length())
        for a,b in constraints:
            measure(b)
            for value in a.values():
                measure(value)
        for value in objective.values():
            measure(value)
        # Two sparse systems cover gain-scaled projections and their source.
        self._sparse = 2*(256*(m+1)+entries*(96+self._size(self._input_width)))
        self._indices = 192+40*(m+n)+8*n
        cells = m*(n+1)
        self._width = 0
        self._cells = cells
        self._lists = 64*(m+1)+8*m
        self.observe(Fraction(1))
        self._charge("solves",self.used["solves"]+1)
        self._charge("cells",max(cells,self.used["cells"]))
        self._charge("total_cells",self.used["total_cells"]+cells)

    @staticmethod
    def _size(bits):
        return 104+8*((bits+29)//30)

    def observe(self,value):
        """Uniform storage model per tableau, rounded up to 30-bit limbs."""
        width = max(value.numerator.bit_length(),value.denominator.bit_length())
        if width>self._width:
            self._width = width
            self._charge("bits",max(width,self.used["bits"]))
            # One reference, Fraction, and two unshared integer objects.
            estimate = self._lists+self._cells*self._size(width)
            self._charge("table_bytes",max(estimate,self.used["table_bytes"]))
            # Elimination subtracts a product. A reduced cost may sum
            # objective products with pairwise coprime denominators.
            terms = self._objective+1
            bits = max(3*width+1,terms*(width+self._input_width)+terms.bit_length())
            workspace = estimate+self._sparse+self._indices+8*self._size(bits)
            self._charge("workspace_bytes",max(workspace,self.used["workspace_bytes"]))
        return value

    def pivot(self):
        self._charge("pivots",self.used["pivots"]+1)


def _feasible(n, constraints, objective=None, *, lp=None):
    """Rational dual feasibility then optional primal maximization. x>=0 and A x <= b."""
    if lp:
        lp.solve(constraints,n,objective)
    def cell(x):
        return lp.observe(x) if lp else x
    rows = [[cell(Fraction(b))]+[cell(Fraction(a.get(i,0))) for i in range(n)] for a,b in constraints]
    basic = list(range(n,n+len(rows)))
    free = list(range(n))
    # basic = RHS - row @ free. Bland's rule resolves degeneracy.
    while True:
        i = min((i for i,r in enumerate(rows) if r[0]<0),key=basic.__getitem__,default=None)
        if i is None:
            j = None
            if objective:
                def cost(j):
                    return objective.get(free[j],0)-sum(
                        objective[k]*row[j+1] for k,row in zip(basic,rows) if k in objective)
                j = min((j for j in range(n) if cost(j)>0),key=free.__getitem__,default=None)
            if j is None:
                values = [Fraction(0)]*n
                for k,r in zip(basic,rows):
                    if k<n:
                        values[k] = r[0]
                return values
            i = min((i for i,r in enumerate(rows) if r[j+1]>0),
                    key=lambda i:(rows[i][0]/rows[i][j+1],basic[i]))
        else:
            j = min((j for j in range(n) if rows[i][j+1]<0),key=free.__getitem__,default=None)
            if j is None:
                return None
        if lp:
            lp.pivot()
        basic[i],free[j] = free[j],basic[i]
        pivot,rows[i][j+1] = rows[i][j+1],Fraction(1)
        for col,v in enumerate(rows[i]):
            rows[i][col] = cell(v/pivot)
        for k,row in enumerate(rows):
            if k!=i and row[j+1]:
                scale,row[j+1] = row[j+1],Fraction(0)
                for col,u in enumerate(rows[i]):
                    row[col] = cell(row[col]-scale*u)


def _scaled(n,constraints,start):
    # Homogenize by meter gain h, so w=h*x and w[start]=1.
    scaled = [({**a,n:-b},0) for a,b in constraints]
    scaled.extend([({start:1},1),({start:-1},-1)])
    return scaled


def _ranges(n,constraints,meters,names,origins,lp):
    """Return marginal outer bounds over the coupled calibration polytope."""
    from math import nextafter, inf
    result = []
    for j,meter in enumerate(meters):
        start = 4*j
        scaled = _scaled(n,constraints,start)
        bounds = dict(id=meter["id"])
        for i,key in enumerate(("gain_counts",)+names):
            if key not in meter:
                continue
            col = start+i if i else n
            shift = origins[meter["id"]][i-1] if i else 0
            band = []
            for sign in (-1,1):
                opt = _feasible(n+1,scaled,{col:sign},lp=lp)[col]+shift
                x = float(opt)
                band.append(nextafter(x,sign*inf) if sign*x<sign*opt else x)
            bounds[key] = band
        result.append(bounds)
    return result


def mix_ranges(boxes,i):
    return {k:[min(b["profiles"][k][i][0] for b in boxes),
               max(b["profiles"][k][i][1] for b in boxes)] for k in boxes[0]["profiles"]}


class ProfileMix:
    """One simplex per time knot, shared by all instruments and lots."""
    def __init__(self,names,times=None):
        self.names = tuple(names)
        self.times = (None,)
        if times is not None:
            if not isinstance(times,list) or len(times)<2:
                raise ValueError("give at least two profile_times_s")
            self.times = tuple(map(_number,times))
            if any(a>=b for a,b in zip(self.times,self.times[1:])):
                raise ValueError("profile_times_s must increase")

    def covers(self,t):
        return self.times==(None,) or self.times[0]<=t<=self.times[-1]

    def at(self,t):
        from bisect import bisect_left
        if self.times==(None,):
            return [(None,1)]
        j = bisect_left(self.times,t)
        if j==len(self.times) or t<self.times[0]:
            raise ValueError("measurement time outside profile_times_s")
        if t==self.times[j]:
            return [(t,1)]
        a,b = self.times[j-1:j+1]
        return [(a,(b-t)/(b-a)),(b,(t-a)/(b-a))]

    def report(self,values):
        if self.times==(None,):
            return values[None]
        return [dict(time_s=float(a),weights=values[a]) for a in self.times]


def _correlate(n,constraints,powers,weights,optical,products):
    """Outer McCormick relaxation for one static response per scan and specimen."""
    for key,spans in optical.items():
        knots = [t for t in weights if (t,key) in powers]
        if len(knots)<2:
            continue
        shared = {}
        for time in knots:
            # P(t) = sum_k w(t,k) * [a(k) + (b(k)-a(k))*x(k)].
            balance = {powers[time,key]:1}
            for name,w in weights[time].items():
                a,b = spans[name]
                balance[w] = -a
                if a==b:
                    continue
                if name not in shared:
                    shared[name] = n
                    constraints.append(({n:1},1))
                    n += 1
                x,z = shared[name],n
                products.setdefault(x,[]).append((w,z))
                n += 1
                # max(0,w+x-1) <= z <= min(w,x). All LP variables >= 0.
                constraints.extend([({z:1,w:-1},0),({z:1,x:-1},0),({w:1,x:1,z:-1},1)])
                balance[z] = a-b
            constraints.extend([(balance,0),({k:-v for k,v in balance.items()},0)])
    return n


def _joint(meters,data,inner,standards,query=None,ranges=False,lp=None,mixture=None,remeasure=None,product_usage=None):
    """Normalize all count inequalities by positive gains, retaining one
    unknown power per common sample. Scale dark coefficients from minima."""
    constraints = []
    weights = {}
    offset_col = 4*len(meters)
    if mixture:
        for time in mixture.times:
            block = {name:offset_col+i for i,name in enumerate(mixture.names)}
            weights[time] = block
            constraints.extend([({u:sign for u in block.values()},sign) for sign in (-1,1)])
            offset_col += len(block)
    powers = {}
    optical = {}
    origins = {}
    names = ("dark_counts","drift_counts_s","quadratic_counts_s2")
    for j,meter in enumerate(meters):
        start = j*4
        key = meter["id"]
        lo,hi = _pair(meter["gain_counts"])
        constraints.extend([({start:1},1/lo),({start:-1},-1/hi)])
        base = []
        for k,name in enumerate(names,1):
            a,b = _pair(meter.get(name,[0,0]))
            base.append(a)
            constraints.append(({start:a-b,start+k:1},0))
        origins[key] = base

        def observe(strip,common=None):
            low,high,t,span = strip
            mixed = isinstance(span,dict)
            left,right = (0,0) if mixed else span
            d,r,q = base
            offset = d+t*r+t*t*q
            # lower <= power <= upper after dark subtraction and scaling
            lower = {start:low-offset,start+1:-1,start+2:-t,start+3:-t*t}
            upper = {start:offset-high,start+1:1,start+2:t,start+3:t*t}
            # For a fixed optical cell, the power at an intermediate
            # time is a convex combination of the same two knot powers.
            for time,factor in (mixture.at(t) if mixed else [(None,1)]):
                if common is not None:
                    token = time,common
                    if token not in powers:
                        u = powers[token] = offset_col+len(powers)
                        top,bottom = {u:1},{u:-1}
                        if mixed:
                            optical[common] = span
                            for k,v in weights[time].items():
                                top[v],bottom[v] = -span[k][1],span[k][0]
                        constraints.extend([(top,right),(bottom,-left)])
                    u = powers[token]
                    lower[u],upper[u] = -factor,factor
                    left = right = 0
                elif mixed:
                    # The inner witness accepts the entire optical interval.
                    for k,v in weights[time].items():
                        lower[v] = -factor*span[k][0 if inner else 1]
                        upper[v] = factor*span[k][1 if inner else 0]
            constraints.extend([(lower,left if inner else right),(upper,-right if inner else -left)])

        for ref in meter["references"]:
            observe(_strip(ref,(ref["power"],ref["power"])))
        for standard in standards:
            for sample in standard["readings"]:
                if sample["instrument"]==key:
                    observe(_strip(sample,standard["fraction"]),standard["id"])
        for sample,group in data[key].items():
            for strip in group:
                observe(strip,None if inner else sample)
        if query and query[0]==key:
            observe(query[1])
    if optical and len(weights)>1:
        # Include forecast knots of previously observed rows even when no
        # reading was taken there. Other rows still use direct interval bounds.
        if remeasure:
            for item in remeasure[0]:
                key = item["lot"],item["row"]
                t = _number(item["time_s"])
                if key in optical and mixture.covers(t):
                    for time,_ in mixture.at(t):
                        powers.setdefault((time,key),offset_col+len(powers))

    n = offset_col+len(powers)
    products = {}
    if optical and len(weights)>1:
        n = _correlate(n,constraints,powers,weights,optical,products)
    if remeasure:
        queries,lots,conditional,usage = remeasure
        if conditional and _feasible(n,constraints,lp=lp) is None:
            return None
        return _predict_counts(n,constraints,meters,origins,powers,weights,queries,lots,lp,mixture,products,usage)
    if ranges:
        from math import nextafter, inf
        out = dict(outer_calibration=_ranges(n,constraints,meters,names,origins,lp))
        if weights:
            values = {}
            for time,block in weights.items():
                bands = values[time] = {}
                for name,col in block.items():
                    bands[name] = []
                    for sign in (-1,1):
                        opt = _feasible(n,constraints,{col:sign},lp=lp)[col]
                        x = float(opt)
                        bands[name].append(nextafter(x,sign*inf) if sign*x<sign*opt else x)
            out["outer_profile_weights"] = mixture.report(values)
        return out
    if product_usage and products:
        # No gain scaling in this feasibility problem. Fix the homogenizing
        # coordinate to unity and give all surviving leaves equal priority.
        fixed = constraints+[({n:1},1),({n:-1},-1)]
        point = _product_bound(n,fixed,{},products,product_usage,lp)
    else:
        point = _feasible(n,constraints,lp=lp)
    if point is None:
        return None
    calibration = []
    for j,meter in enumerate(meters):
        key = meter["id"]
        gain = 1/point[4*j]
        result = dict(id=key,gain_counts=float(gain))
        for k,name in enumerate(names,1):
            if name in meter:
                result[name] = float(origins[key][k-1]+gain*point[4*j+k])
        calibration.append(result)
    values = {a:{k:float(point[v]) for k,v in block.items()} for a,block in weights.items()}
    return dict(calibration=calibration,
                **(dict(profile_weights=mixture.report(values)) if weights else {}),
                standard_fractions={s["id"]:float(point[powers[None,s["id"]]]) for s in standards})


def _measurement(row,span):
    if isinstance(span,dict):
        return (*_strip(row,(0,1))[:3],{k:_pair(v) for k,v in span.items()})
    return _strip(row,span)


def _coupled(data):
    seen = set()
    for rows in data.values():
        if seen.intersection(rows):
            return True
        seen.update(rows)
    return False


def assess(meters, records, limit, repeats=None, standards=(), calibration_ranges=False, *, lp=None, mixture=None, regions=False, max_product_splits=None):
    """Search the Cartesian product by pruning entire groups of lot boxes."""
    def report(status, witness=None, budget=False):
        out = dict(status=status, visited=visited, budget=budget, witness=witness)
        if usage:
            out["product_usage"] = dict(limit=usage["limit"],splits=usage["splits"],
                                        relaxed_checks=usage["relaxed_extrema"])
        if regions:
            out["regions"] = retained
        if calibration_ranges and status!="excluded":
            out.update(project(all_groups,False,ranges=True))
        return out

    usage = dict(limit=max_product_splits,splits=0,relaxed_extrema=0) if max_product_splits else None
    retained = []
    repeats = repeats or {}
    visited = 0
    if type(limit) is not int or limit <= 0:
        raise ValueError("positive integer max_groups required")
    if not meters or len({m["id"] for m in meters}) != len(meters):
        raise ValueError("supply distinct shared instruments")
    certified = {r["instrument"] for s in standards if s.get("certified") for r in s["readings"]}
    for m in meters:
        if not all(isinstance(m[k],str) and m[k].strip() for k in ("id","source")) or (not m["references"] and m["id"] not in certified):
            raise ValueError("name and source each shared meter with timed references")
        if lp or mixture:
            if _pair(m["gain_counts"])[0]<=0:
                raise ValueError("shared gain must be positive")
            _pair(m["drift_counts_s"])
            _pair(m["dark_counts"])
            for row in m["references"]:
                if not 0<=_number(row["power"])<=1:
                    raise ValueError("invalid standard power fraction")
                _strip(row,(0,1))
        else:
            _project(m, [], False)
    groups = []
    for lot, result in records:
        held = lot["role"] == "holdout"
        for k,v in lot["readings"].items():
            if "time_s" in v:
                for obs in [v]+repeats.get((lot["id"],k),[]):
                    _strip(obs, (0,1))
        groups.append([(b, b["inside"] and (not held or b["verification"] == "inside"))
                       for b in result["boxes"] if not held or b["verification"] != "excluded"])
    if not all(groups):
        return report("excluded")

    def project(groups, inner, ranges=False):
        data = {m["id"]: {} for m in meters}
        for group,(lot, result) in zip(groups, records):
            for k,v in lot["readings"].items():
                if "time_s" in v:
                    i = result["row_ids"].index(k)
                    span = (min(b["ranges"][i][0] for b,_ in group),
                            max(b["ranges"][i][1] for b,_ in group))
                    if mixture:
                        span = mix_ranges([b for b,_ in group],i)
                    key = lot["id"],k
                    for obs in [v]+repeats.get(key,[]):
                        data[obs["instrument"]].setdefault(key,[]).append(_measurement(obs,span))
        if lp or mixture or standards or ranges or _coupled(data):
            return _joint(meters,data,inner,standards,ranges=ranges,lp=lp,mixture=mixture,product_usage=usage)
        projections = []
        for m in meters:
            rows = data[m["id"]].values()
            projections.append(_project(m,[v for row in rows for v in row],inner,
                                        [row for row in rows if len(row)>1]))
        return dict(calibration=projections) if all(projections) else None

    all_groups = groups
    def summarize(groups):
        lots = {}
        for (lot,r),group in zip(records,groups):
            boxes = [b for b,_ in group]
            lots[lot["id"]] = dict(boxes=[b["box"] for b in boxes],
                fractions={name:[min(b["ranges"][i][0] for b in boxes),
                                 max(b["ranges"][i][1] for b in boxes)]
                           for i,name in enumerate(r["row_ids"])})
            if mixture:
                lots[lot["id"]]["profile_fractions"] = {
                    name:mix_ranges(boxes,i) for i,name in enumerate(r["row_ids"])}
        return lots

    pending = [groups]
    witness = None
    coarse = False
    possible = False
    while pending and visited < limit:
        groups = pending.pop()
        visited += 1
        if not project(groups, False):
            continue
        k = max(range(len(groups)), key=lambda i: len(groups[i]))
        mid = len(groups[k])//2
        # Reserve one visit per pending branch so every surviving region
        # can carry valid outer projections even when the budget runs out.
        split = mid and (not regions or visited+len(pending)+2<=limit)
        if split and regions:
            for half in (groups[k][mid:], groups[k][:mid]):
                pending.append(groups[:k]+[half]+groups[k+1:])
            continue
        local = None
        chosen = [[b for b in group if b[1]][:1] for group in groups]
        if all(chosen):
            calibration = project(chosen, True)
            if calibration:
                boxes = {lot["id"]: group[0][0]["box"] for group,(lot,_) in zip(chosen,records)}
                local = dict(calibration,boxes=boxes)
                if not regions:
                    return report("feasible",local)
                witness = witness or local
        if regions:
            coarse |= bool(mid)
            retained.append(dict(lots=summarize(groups),coarse=bool(mid),
                                 status="feasible" if local else "possible",
                                 witness=local,**project(groups,False,ranges=True)))
            continue
        if not mid:
            possible = True
            continue
        for half in (groups[k][mid:], groups[k][:mid]):
            pending.append(groups[:k]+[half]+groups[k+1:])
    if regions:
        return report("feasible" if witness else "possible" if retained else "excluded",witness,coarse)
    return report("possible" if pending or possible else "excluded", budget=bool(pending))


def forecast(meters, training, repeats, held, queries, steps, standards=(), *, lp=None, mixture=None, product_usage=None):
    """Outer count ranges under training constraints, independent of held observations."""
    from math import inf, nextafter
    if not queries or type(steps)!=int or steps<1:
        raise ValueError("supply count queries and a positive bisection count")
    instruments = {m["id"]:m for m in meters}
    spans = {h["id"]:h["blind_fractions"] for h in held}
    groups = {key:{} for key in instruments}
    for lot,result in training:
        if lot["role"]!="fit":
            raise ValueError("only training lots may constrain a forecast")
        for name,reading in lot["readings"].items():
            if "time_s" not in reading:
                continue
            i = result["row_ids"].index(name)
            ranges = [box["ranges"][i] for box in result["boxes"]]
            span = min(a for a,b in ranges),max(b for a,b in ranges)
            if mixture:
                span = mix_ranges(result["boxes"],i)
            key = lot["id"],name
            for item in [reading]+repeats.get(key,[]):
                groups[item["instrument"]].setdefault(key,[]).append(_measurement(item,span))

    def outward(x,direction):
        y = float(x)
        return nextafter(y,direction) if (y<x if direction>0 else y>x) else y

    predictions = []
    for query in queries:
        if (set(query)!={"instrument","lot","row","time_s"} or query["instrument"] not in instruments
                or query["row"] not in spans.get(query["lot"],{})):
            raise ValueError("specify a shared meter, holdout lot, row and time_s")
        meter = instruments[query["instrument"]]
        if not _valid(meter,query):
            predictions.append(dict(query,counts=None,reason="outside_valid_s",valid_s=meter["valid_s"]))
            continue
        t = _number(query["time_s"])
        if mixture and not mixture.covers(_number(query["time_s"])):
            predictions.append(dict(query,counts=None,reason="outside_profile_times_s"))
            continue
        span = spans[query["lot"]][query["row"]]
        if span is None:
            predictions.append(dict(query,counts=None))
            continue
        if product_usage:
            # Optimize under training constraints only. Held response bounds
            # enter the objective, never the calibration equations.
            boxes = {h["id"]:h for h in held}
            result = _joint(meters,groups,False,standards,lp=lp,mixture=mixture,
                            remeasure=([query],boxes,False,product_usage))
            if result is None:
                predictions.append(dict(query,counts=None,reason="excluded_training_relaxation"))
            else:
                predictions.append(dict(result[0],method="scaled_product_extrema"))
            continue
        x = _pair(span)
        low,high = _pair(meter["dark_counts"])
        for coefficient,bounds in [(t,meter["drift_counts_s"]),(t*t,meter.get("quadratic_counts_s2",[0,0]))]:
            shifts = [coefficient*v for v in _pair(bounds)]
            low += min(shifts)
            high += max(shifts)
        products = [g*f for g in _pair(meter["gain_counts"]) for f in x]
        low += min(products)
        high += max(products)
        rows = groups[meter["id"]].values()
        strips = [v for group in rows for v in group]
        repeated = [group for group in rows if len(group)>1]

        if mixture:
            end = next(h for h in held if h["id"]==query["lot"])["profile_fractions"][query["row"]]
            x = {k:_pair(v) for k,v in end.items()}

        def possible(a,b):
            if lp or mixture or standards or _coupled(groups):
                return _joint(meters,groups,False,standards,(meter["id"],(a,b,t,x)),lp=lp,mixture=mixture) is not None
            return _project(meter,strips+[(a,b,t,x)],False,repeated) is not None

        lo,left,right,hi = low,high,low,high
        for _ in range(steps):
            mid = (lo+left)/2
            if possible(low,mid):
                left = mid
            else:
                lo = mid
            mid = (right+hi)/2
            if possible(mid,high):
                right = mid
            else:
                hi = mid
        predictions.append(dict(query,counts=[outward(lo,-inf),outward(hi,inf)],
                                bracket_width_counts=outward(max(left-lo,hi-right),inf)))
    return predictions


def _product_bound(n,scaled,objective,products,usage,lp):
    """Tighten a scaled LP maximum by splitting the shared optical response."""
    if not usage or not products:
        return _feasible(n+1,scaled,objective,lp=lp)
    from heapq import heappush, heappop
    pending = []
    serial = 0

    def push(bounds):
        nonlocal serial
        rows = list(scaled)
        for x,(a,b) in bounds.items():
            rows.extend([({x:1,n:-b},0),({x:-1,n:a},0)])
            for w,z in products[x]:
                # Local McCormick envelope on x/g in [a,b], w/g in [0,1].
                rows.extend([({w:a,z:-1},0),({z:1,w:-b},0),
                              ({x:1,w:b,n:-b,z:-1},0),({z:1,x:-1,w:-a,n:a},0)])
        point = _feasible(n+1,rows,objective,lp=lp)
        if point is not None:
            score = sum(point[i]*v for i,v in objective.items())
            serial += 1
            heappush(pending,(-score,serial,point,bounds))

    push({})
    while pending:
        _,_,point,bounds = heappop(pending)
        # All variables have been multiplied by gain g, including the
        # product z. A physical product therefore satisfies g*z = x*w.
        gap,x = max((abs(point[n]*point[z]-point[u]*point[w]),u)
                    for u,terms in products.items() for w,z in terms)
        if not gap:
            return point
        if usage["splits"]>=usage["limit"]:
            usage["relaxed_extrema"] += 1
            return point
        usage["splits"] += 1
        lo,hi = bounds.get(x,(Fraction(0),Fraction(1)))
        mid = (lo+hi)/2
        for a,b in ((lo,mid),(mid,hi)):
            push({**bounds,x:(a,b)})
    return None


def _predict_counts(n,constraints,meters,origins,powers,weights,queries,lots,lp,mixture,products,usage):
    from math import inf,nextafter
    indices = {m["id"]:i for i,m in enumerate(meters)}
    predictions = []
    for query in queries:
        j = indices[query["instrument"]]
        meter = meters[j]
        if not _valid(meter,query):
            predictions.append(dict(query,counts=None,reason="outside_valid_s"))
            continue
        if mixture and not mixture.covers(_number(query["time_s"])):
            predictions.append(dict(query,counts=None,reason="outside_profile_times_s"))
            continue
        key = query["lot"],query["row"]
        lot = lots[key[0]]
        start = 4*j
        scaled = _scaled(n,constraints,start)
        t = _number(query["time_s"])
        d,r,q = origins[meter["id"]]
        shift = d+r*t+q*t*t
        band = []
        for i,sign in enumerate((-1,1)):
            # Multiplying the inverse-gain variables by gain makes both
            # the count of a replicated sample and the dark law linear.
            coeff = {start+1:1,start+2:t,start+3:t*t}
            for time,factor in (mixture.at(t) if mixture else [(None,1)]):
                if (time,key) in powers:
                    coeff[powers[time,key]] = factor
                elif weights:
                    for name,col in weights[time].items():
                        coeff[col] = factor*_number(lot["profile_fractions"][key[1]][name][i])
                else:
                    coeff[n] = _number(lot["fractions"][key[1]][i])
            point = _product_bound(n,scaled,{k:sign*v for k,v in coeff.items()},products,usage,lp)
            if point is None:
                if usage:
                    return None
                raise ValueError("inconsistent archived process region")
            opt = shift+sum(point[k]*v for k,v in coeff.items())
            x = float(opt)
            band.append(nextafter(x,sign*inf) if sign*x<sign*opt else x)
        predictions.append(dict(query,counts=band))
    return predictions


def remeasure(meters,lots,repeats,standards,region,queries,mixture,lp,windows=None,product_usage=None):
    data = {m["id"]:{} for m in meters}
    boxes = region["lots"]
    for lot in lots:
        cell = boxes[lot["id"]]
        spans = cell["profile_fractions"] if mixture else cell["fractions"]
        for name,reading in lot["readings"].items():
            key = lot["id"],name
            for sample in [reading]+repeats.get(key,[]):
                data[sample["instrument"]].setdefault(key,[]).append(_measurement(sample,spans[name]))
    if windows is not None:
        for query,window in zip(queries,windows,strict=True):
            if window is None:
                continue
            key = query["lot"],query["row"]
            cell = boxes[key[0]]
            span = cell["profile_fractions" if mixture else "fractions"][key[1]]
            optical = {k:_pair(v) for k,v in span.items()} if mixture else _pair(span)
            strip = (*_pair(window),_number(query["time_s"]),optical)
            data[query["instrument"]].setdefault(key,[]).append(strip)
    return _joint(meters,data,False,standards,lp=lp,mixture=mixture,
                  remeasure=(queries,boxes,windows is not None,product_usage))
