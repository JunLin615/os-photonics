"""First moment of nonnegative layer power above an isothermal backing."""
from fractions import Fraction
from math import fsum, isfinite


def depth_bounds(thickness_m, power_W, total_W, scale_range=(1., 1.), *, spans=()):
    """Outer bounds. Layers are listed from illuminated face to backing."""
    def interval(pair):
        lo, hi = pair
        if not (isfinite(lo) and isfinite(hi) and 0 <= lo <= hi):
            raise ValueError("expected ordered nonnegative finite bounds")
        return lo, hi

    lo, hi = interval(total_W)
    thin, thick = interval(scale_range)
    if not thin or not thickness_m or len(thickness_m) != len(power_W):
        raise ValueError("supply one power interval per layer and positive scales")
    if any(not isfinite(t) or t <= 0 for t in thickness_m):
        raise ValueError("expected positive nominal thickness in metres")
    lower, upper = zip(*(interval(pair) for pair in power_W))
    lo, hi = max(lo, fsum(lower)), min(hi, fsum(upper))
    if lo > hi:
        raise ValueError("total inconsistent with layer bounds")

    # Prefix power P[j]-P[i] in [a,b] becomes two directed bounds.
    # Exact binary rationals prevent spurious negative cycles from
    # roundoff in repeated relaxation.
    count = len(lower)
    arcs = []
    if spans:
        def add(i, j, pair):
            if type(i) is not int or type(j) is not int or not 0 <= i < j <= count:
                raise ValueError("expected a nonempty half-open segment range")
            a, b = interval(pair)
            arcs.extend([(i,j,Fraction(b)),(j,i,-Fraction(a))])

        add(0,count,total_W)
        for i, pair in enumerate(power_W):
            add(i,i+1,pair)
        for i,j,pair in spans:
            add(i,j,pair)

    def allocation(high):
        # For the minimum, solve instead for the largest -P.
        graph = arcs if high else [(j,i,w) for i,j,w in arcs]
        dist = [Fraction(0)] + [None]*count
        for _ in range(count+1):
            changed = False
            for i,j,w in graph:
                if dist[i] is not None and (dist[j] is None or dist[i]+w < dist[j]):
                    dist[j] = dist[i]+w
                    changed = True
            if not changed:
                sign = 1 if high else -1
                return [float(sign*(b-a)) for a,b in zip(dist,dist[1:])]
        raise ValueError("inconsistent power spans")

    edges = [0.]
    for t in reversed(thickness_m):
        edges.append(edges[-1]+t)
    edges.reverse()

    def extreme(high):
        # The largest distance from the sink is in layer zero. Put
        # excess power there first to maximize the first moment.
        if arcs:
            p = allocation(high)
            target = fsum(p)
        else:
            target = hi if high else lo
            p = list(lower)
            extra = target-fsum(p)
            for i in (range(len(p)) if high else reversed(range(len(p)))):
                take = min(extra, upper[i]-p[i])
                p[i] += take
                extra -= take
        scale = thick if high else thin
        z = [scale*x for x in (edges[:-1] if high else edges[1:])]
        moment = fsum(x*w for x,w in zip(z,p))
        height = scale*edges[0]
        if not isfinite(moment) or not isfinite(height) or abs(fsum(p)-target)>1e-12*target:
            raise ArithmeticError("unresolved power or depth")
        return dict(power_W=p, total_W=fsum(p), z_m=z, height_m=height, moment_W_m=moment)

    a, b = extreme(False), extreme(True)
    return dict(moment_W_m=[a["moment_W_m"], b["moment_W_m"]], lower=a, upper=b)


def plate_interfaces(result, *, power_W, area_m2, k_W_mK, rear_K, source,
                     contacts_m2K_W=None, front_K=None, front_m2K_W=0., rear_m2K_W=0.):
    """Steady temperatures at both faces of each homogeneous 1D element."""
    layers = result["depth"]["elements"]
    n = len(layers)
    contacts = [0.]*(n-1) if contacts_m2K_W is None else list(contacts_m2K_W)
    if (not isinstance(source, str) or not source.strip() or len(k_W_mK) != n
            or len(contacts) != n-1 or not n):
        raise ValueError("supply provenance, one conductivity per layer and internal contact resistances")
    if (not all(isfinite(x) and x>0 for x in [area_m2,rear_K,*k_W_mK])
            or not all(isfinite(x) and x>=0 for x in [power_W,front_m2K_W,rear_m2K_W,*contacts])
            or (front_K is not None and not (isfinite(front_K) and front_K>0))
            or (front_K is None and front_m2K_W)):
        raise ValueError("invalid dimensions, properties or boundaries")
    if any(not isfinite(v) or abs(v)>1e-9 for v in
           [result["balance_error"],result["depth"]["closure"],*result["layer_closure"]]):
        raise ValueError("unresolved optical power")
    resistance, drops, prefix = [], [], []
    accumulated = 0.
    for layer, k, contact in zip(layers,k_W_mK,contacts+[0.]):
        left, right = layer["nodal"]
        length = layer["thickness_nm"]
        if (not isfinite(length) or length<=0 or min(left,right)<0 or
                not all(map(isfinite,(left,right,layer["fraction"]))) or
                abs(left+right-layer["fraction"])>1e-12):
            raise ValueError("invalid optical element or negative nodal heating")
        r = length*1e-9/(k*area_m2)
        resistance.append(r)
        drops.append((accumulated+left*power_W)*r)
        accumulated += (left+right)*power_W
        prefix.append(accumulated)
        drops.append(accumulated*contact/area_m2)
    if abs(accumulated-result["A"]*power_W)>1e-9*power_W:
        raise ValueError("absorption mismatch")
    total_R = fsum(resistance)+(fsum(contacts)+front_m2K_W+rear_m2K_W)/area_m2
    front = 0. if front_K is None else (
        fsum(drops)+(rear_K-front_K)+accumulated*rear_m2K_W/area_m2)/total_R
    rear = accumulated-front
    T = rear_K + rear*rear_m2K_W/area_m2
    faces = []
    for i in reversed(range(n)):
        if i<n-1:
            T += (prefix[i]-front)*contacts[i]/area_m2
        entry = T+drops[2*i]-front*resistance[i]
        if not (0 < entry < float("inf") and 0 < T < float("inf")):
            raise ArithmeticError("unresolved interface temperatures")
        faces.append([entry,T])
        T = entry
    return dict(source=source,faces_K=faces[::-1],front_out_W=front,rear_out_W=rear,
                front_residual_K=None if front_K is None else T-front_K-front*front_m2K_W/area_m2)


def plate_peak(result, **boundary):
    """Enclose the peak with interface values and one-sided thermal tangents."""
    original = result["depth"]["elements"]
    count = len(original)
    config = dict(boundary)
    k = config.pop("k_W_mK")
    contacts = config.pop("contacts_m2K_W", None)
    if contacts is None:
        contacts = [0.]*(count-1)
    if len(k)!=count or len(contacts)!=count-1:
        raise ValueError("expected properties per original layer")
    layers, conductivity, gaps, labels = [], [], [], []
    for i,layer in enumerate(original):
        length = layer["thickness_nm"]
        sections = layer.get("sections") or [dict(range_nm=[0.,length],nodal=layer["nodal"])]
        end = 0.
        for j,part in enumerate(sections):
            lo, hi = part["range_nm"]
            if abs(lo-end) > 1e-9*length:
                raise ValueError("missing section coverage")
            if i or j:
                gaps.append(0. if j else contacts[i-1])
            end = hi
            labels.append(dict(layer=i,range_nm=[lo,hi]))
            layers.append(dict(thickness_nm=hi-lo,nodal=part["nodal"],fraction=sum(part["nodal"])))
            conductivity.append(k[i])
        if abs(length-end)>1e-9*length:
            raise ValueError("incomplete optical layer")
    mesh = dict(result,depth=dict(result["depth"],elements=layers))
    solution = plate_interfaces(mesh,k_W_mK=conductivity,contacts_m2K_W=gaps,**config)
    current = -solution["front_out_W"]
    lower = max(max(row) for row in solution["faces_K"])
    ceilings = []
    areas = [[] for _ in original]
    for layer, pair, value, label in zip(layers,solution["faces_K"],conductivity,labels):
        heat = layer["fraction"]*config["power_W"]
        upper = max(pair)
        # Endpoint tangents meet at the source centroid even for a
        # monotone profile. Their excess over the chord is triangular.
        fraction = layer["nodal"][1]/layer["fraction"] if heat else 0.
        R = layer["thickness_nm"]*1e-9/(value*config["area_m2"])
        if current < 0 < current+heat:
            upper = max(upper,pair[0]-R*current*fraction)
        mean = sum(pair)/2
        extra = R*heat*fraction*(1-fraction)/2
        areas[label["layer"]].append(
            (mean, mean+extra, layer["thickness_nm"]))
        ceilings.append(upper)
        current += heat
    means = [[fsum(row[k]*row[2] for row in group)/fsum(row[2] for row in group)
              for k in (0,1)] for group in areas]
    return dict(mean_K=means,thickness_nm=[layer["thickness_nm"] for layer in original],
                peak_K=[lower,max(ceilings)],section_solution=solution,
                possible_sections=[label for label,u in zip(labels,ceilings) if u>=lower])


def probe_phase(thermal, *, wavelength_nm, reference_K, ambient_n, layers, source):
    """First-order single-pass propagation phase between fixed planes."""
    from math import pi
    if (not isinstance(source, str) or not source.strip()
            or not all(isfinite(v) and v>0 for v in (wavelength_nm, reference_K, ambient_n))
            or not layers or len(layers)!=len(thermal["mean_K"])
            or len(layers)!=len(thermal["thickness_nm"])):
        raise ValueError("require sourced, positive probe parameters and one law per layer")
    paths = []
    for law, bounds, length in zip(layers,thermal["mean_K"],thermal["thickness_nm"]):
        n, slope, alpha = law["n"],law["dn_dK"],law["expansion_per_K"]
        lo, hi = bounds
        if not (0 < lo <= hi and n > 0 and length > 0 and
                all(map(isfinite,(lo,hi,length,n,slope,alpha)))):
            raise ValueError("invalid mean temperature or probe law")
        coefficient = length*(slope + (n-ambient_n)*alpha)
        paths.append(sorted(coefficient*(v-reference_K) for v in bounds))
    total = list(map(fsum,zip(*paths)))
    phase = [2*pi*x/wavelength_nm for x in total]
    if not all(map(isfinite,phase)):
        raise ArithmeticError("unresolved probe phase")
    return dict(source=source,layer_opd_nm=paths,opd_nm=total,phase_rad=phase)
