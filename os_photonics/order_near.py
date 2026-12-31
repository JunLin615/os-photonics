"""Read trusted order-bank/1 exterior spectra with the standard library."""
import cmath
import json
import math
import sys


def _real(value):
    if type(value) not in (int,float) or not math.isfinite(value):
        raise ValueError("require finite real numbers")
    return value


def _field(rows,side,drive,wave,point):
    x,y,d = point
    e,h = [0j]*3,[0j]*3
    for row in rows:
        if row["side"]!=side:
            continue
        a,b = row["K"]
        q = complex(*row["q"])
        phase = cmath.exp(2j*math.pi/wave*(a*x+b*y+q*(d if side=="T" else -d)))
        u,v = [phase*sum(complex(*z)*w for z,w in zip(r,drive)) for r in (row["xy_ps"] if "xy_ps" in row else row["xy_xy"])]
        z = -(a*u+b*v)/q
        for i,(electric,magnetic) in enumerate(zip((u,v,z),(b*z-q*v,q*u-a*z,a*v-b*u))):
            e[i] += electric
            h[i] += magnetic/376.730313
    return e,h


def read(bank, *, wavelength_nm, angle_deg, side, ps_V_m, points_nm,
         tolerance_V_m, tolerance_A_m, azimuth_deg=0):
    """Evaluate outgoing-only fields at [x,y,outward distance] from the chosen face."""
    if (bank["schema"]!="os-photonics/order-bank/1" or bank["solver"]!="crossed"
            or side not in ("R","T") or not points_nm or len(ps_V_m)!=2
            or min(_real(tolerance_V_m),_real(tolerance_A_m))<0):
        raise ValueError("expected crossed table, side R/T, p,s drive, points and tolerances")
    drive = [complex(_real(a),_real(b)) for a,b in ps_V_m]
    key = (_real(wavelength_nm),_real(angle_deg),_real(azimuth_deg))
    def match(node):
        return (node["wavelength_nm"],node.get("angle_deg",0),node.get("azimuth_deg",0))==key
    found = [r for r in bank["nodes"] if match(r["input"])]
    if not found or "exterior_fields" not in found[0]:
        return dict(status="missing",samples=[])
    row, = found
    samples = []
    def pairs(v):
        return [[z.real,z.imag] for z in v]
    for point in points_nm:
        if len(point)!=3 or not all(math.isfinite(_real(x)) for x in point) or point[2]<0:
            raise ValueError("require x,y and nonnegative outward distance in nm")
        (u,v),(e,h) = [_field(r,side,drive,wavelength_nm,point) for r in row["exterior_fields"]]
        de,dh = [math.hypot(*(abs(a-b) for a,b in zip(p,q))) for p,q in ((u,e),(v,h))]
        flux = .5*(e[0]*h[1].conjugate()-e[1]*h[0].conjugate()).real
        samples.append(dict(point_nm=point,E_V_m=pairs(e),H_A_m=pairs(h),flux_z_W_m2=flux,
                            coarse_E_V_m=pairs(u),coarse_H_A_m=pairs(v),
                            change_V_m=de,change_A_m=dh,
                            resolved=de<=tolerance_V_m and dh<=tolerance_A_m))
    ok = row["status"]=="within_tolerance" and all(s["resolved"] for s in samples)
    return dict(status="within_tolerance" if ok else "unresolved",samples=samples,
                side=side,order_status=row["status"],harmonics=bank["harmonics"])


def _blend(table,cell,key):
    from itertools import product
    from .order_spectrum import _FIELDS, _key, _id
    fields = _FIELDS[:3 if "azimuth_deg" in cell else 2]
    spans = [cell[k] for k in fields]
    t = [(x-a)/(b-a) for x,(a,b) in zip(key,spans)]
    weights = [math.prod(row) for row in product(*[(1-x,x) for x in t])]
    lookup = {_key(r,fields):r for r in table["knots"]}
    rows = [lookup[k] for k in product(*spans)]
    w,angle,azimuth = key
    base = rows[0]["input"]
    g = table["geometry"]
    px = g["period_nm"]
    py = g.get("period_y_nm",px)
    tangent = base.get("incident_n",1)*math.sin(math.radians(angle))
    phi = math.radians(azimuth)
    result = []
    for level in (0,1):
        nodes = [{_id(o):o for o in r["exterior_fields"][level]} for r in rows]
        orders = []
        for side,m,n in nodes[0]:
            a = tangent*math.cos(phi)+m*w/px
            b = tangent*math.sin(phi)+n*w/py
            index = base.get("incident_n" if side=="R" else "substrate_n",1)
            q = cmath.sqrt(index**2-a*a-b*b)*(-1 if side=="R" else 1)
            matrices = [node[side,m,n]["xy_ps"] for node in nodes]
            xy = [[[math.fsum(tensor[i][j][k]*weight for tensor,weight in zip(matrices,weights))
                    for k in range(2)] for j in range(2)] for i in range(2)]
            orders.append(dict(side=side,m=m,n=n,K=[a,b],q=[q.real,q.imag],xy_ps=xy))
        result.append(orders)
    return result


def reduce_grid(bank, *, tolerance_xy, **options):
    """Check both truncations' tangential transfer matrices at held illuminations."""
    from .order_spectrum import reduce_grid as reduce_orders, _key, _FIELDS, _id
    if (_real(tolerance_xy)<0 or bank["solver"]!="crossed"
            or any("exterior_fields" not in row for row in bank["nodes"])):
        raise ValueError("require crossed exterior fields and nonnegative tolerance_xy")
    # Check possible interior cutoffs through the finest retained order.
    table = reduce_orders(dict(bank,harmonics=[bank["harmonics"][-1]]),**options)
    table.update(harmonics=bank["harmonics"],tolerance_xy=tolerance_xy)
    lookup = {_key(row,_FIELDS):row for row in bank["nodes"]}
    for cell in table["cells"]:
        if cell["reasons"]:
            continue
        for check in cell["checks"]:
            key = _key(check,_FIELDS)
            held = lookup[key]["exterior_fields"]
            errors = []
            for approx,actual in zip(_blend(table,cell,key),held):
                truth = {_id(o):o["xy_ps"] for o in actual}
                errors.append(max(abs(complex(*o["xy_ps"][i][j])-complex(*truth[_id(o)][i][j]))
                                  for o in approx for i in range(2) for j in range(2)))
            check["xy_errors"] = errors
            if max(errors)>tolerance_xy and "exterior" not in cell["reasons"]:
                cell["reasons"].append("exterior")
                table["status"] = "unresolved"
    return table


def read_grid(table, **request):
    """Compute outgoing E,H with tested interpolated or original boundary coefficients."""
    from .order_spectrum import read_grid as read_orders, _key, _FIELDS
    if "tolerance_xy" not in table:
        raise ValueError("require near-field grid with held exterior checks")
    key = tuple(_real(request.get(k,0)) for k in _FIELDS)
    result = read_orders(table,*key)
    status = result["status"]
    if status=="exact":
        row, = [row for row in table["knots"] if _key(row,_FIELDS)==key]
    elif status=="interpolated":
        row = dict(input=dict(zip(_FIELDS,key)),status="within_tolerance",
                   exterior_fields=_blend(table,result["cell"],key))
    else:
        return dict(status=status,samples=[],evidence=result)
    bank = dict(schema="os-photonics/order-bank/1",solver="crossed",
                harmonics=table["harmonics"],nodes=[row])
    return dict(read(bank,**request),method=status,evidence=result.get("cell"))


def receive(table, *, wavelength_nm, beams, side, pixels, samples_per_axis,
            tolerance_V_m, tolerance_A_m, tolerance_W):
    """Coherent outward flux on parallel finite windows, including evanescent orders."""
    n = samples_per_axis
    if (type(n) is not int or n<1 or _real(tolerance_W)<0 or not pixels or not beams
            or side not in ("R","T")):
        raise ValueError("require beams, side, windows, positive sampling and nonnegative tolerance")
    points,areas = [],[]
    for pixel in pixels:
        if set(pixel)!={"center_nm","size_nm"}:
            raise ValueError("require center_nm and size_nm")
        x,y,d = map(_real,pixel["center_nm"])
        a,b = map(_real,pixel["size_nm"])
        if min(a,b)<=0 or d<0:
            raise ValueError("require positive window and outward distance >= 0")
        areas.append(a*b*1e-18)
        for k in (n,2*n):
            points.extend([[x+a*((i+.5)/k-.5),y+b*((j+.5)/k-.5),d]
                           for j in range(k) for i in range(k)])
    runs = [read_grid(table,wavelength_nm=wavelength_nm,side=side,points_nm=points,
                      tolerance_V_m=tolerance_V_m,tolerance_A_m=tolerance_A_m,**beam)
            for beam in beams]
    checks = [{k:v for k,v in run.items() if k!="samples"} for run in runs]
    if any(not run["samples"] for run in runs):
        return dict(status="unresolved",checks=checks,pixels=None)

    def flux(group,prefix):
        def total(key,index):
            return sum(complex(*s[prefix+key][index]) for s in group)
        value = (total("E_V_m",0)*total("H_A_m",1).conjugate()
                 -total("E_V_m",1)*total("H_A_m",0).conjugate()).real/2
        return value if side=="T" else -value

    samples = zip(*(r["samples"] for r in runs))
    readings = []
    for area in areas:
        low = [next(samples) for _ in range(n*n)]
        high = [next(samples) for _ in range(4*n*n)]
        power,spatial,harmonic = [area*math.fsum(flux(g,prefix) for g in groups)/len(groups)
                                  for groups,prefix in ((high,""),(low,""),(high,"coarse_"))]
        readings.append(dict(signed_W=power,spatial_change_W=abs(power-spatial),
                             harmonic_change_W=abs(power-harmonic),
                             resolved=max(abs(power-spatial),abs(power-harmonic))<=tolerance_W))
    ok = all(r["status"]=="within_tolerance" for r in runs) and all(p["resolved"] for p in readings)
    return dict(status="within_tolerance" if ok else "unresolved",checks=checks,pixels=readings,
                side=side,wavelength_nm=wavelength_nm,source=table["source"])


def _feedback(np,table,wave,host,xyz,points,nodes,tol_e,tol_h):
    """Weyl propagating return through a prescribed front angular pupil."""
    # d^2 K/q = n dOmega. The source depth is measured toward -z.
    k = 2*math.pi/wave
    kernel = np.zeros((2,len(points),6,len(xyz)*3),complex)
    evidence = []
    if not nodes or sum(_real(n["weight_sr"]) for n in nodes)>2*math.pi+1e-12:
        raise ValueError("supply a positive solid angle quadrature over the front hemisphere")
    for node in nodes:
        theta,phi = [math.radians(_real(node[key])) for key in ("angle_deg","azimuth_deg")]
        if not 0<=theta<math.pi/2 or node["weight_sr"]<=0:
            raise ValueError("require positive weights and front polar angles below 90 degrees")
        direction = np.array([math.sin(theta)*math.cos(phi),math.sin(theta)*math.sin(phi),
                              math.cos(theta)])
        s = np.array([-math.sin(phi),math.cos(phi),0.])
        phase = np.exp(-1j*k*host*((xyz*[1,1,-1])@direction))
        source = 1j*host*node["weight_sr"]/(8*math.pi**2)*phase
        for pol,axis in enumerate((np.cross(s,direction),s)):
            response = read_grid(table,wavelength_nm=wave,angle_deg=node["angle_deg"],
                                 azimuth_deg=node["azimuth_deg"],side="R",
                                 ps_V_m=[[int(i==pol),0] for i in range(2)],points_nm=points,
                                 tolerance_V_m=tol_e,tolerance_A_m=tol_h)
            evidence.append(dict(node=node,polarization="ps"[pol],status=response["status"],
                                 method=response.get("method")))
            if not response["samples"]:
                return None,evidence
            rows = np.array([[[complex(*z) for key in ("E_V_m","H_A_m")
                               for z in row[prefix+key]] for row in response["samples"]]
                             for prefix in ("coarse_","")])
            kernel += rows[...,None]*np.outer(source,axis).ravel()
    return kernel,evidence


def _registration(table,wave,side):
    inputs = [r["input"] for r in table["knots"] if r["input"]["wavelength_nm"]==wave]
    if not inputs or table["solver"]!="crossed" or side not in ("R","T"):
        raise ValueError("use a crossed wavelength knot and a single R/T exterior")
    def media(row):
        return row.get("incident_n",1),row.get("substrate_n",1),row["materials"]
    front,back,materials = media(inputs[0])
    if any(media(row)!=media(inputs[0]) for row in inputs):
        raise ValueError("return requires identical materials across angles")
    return dict(geometry=table["geometry"],harmonics=table["harmonics"],wavelength_nm=wave,
                side=side,incident_n=front,substrate_n=back,materials=materials)


def weyl_bank(table,*,wavelength_nm,side,nodes,both=False):
    """Solve a reusable reflected Green spectrum in either local exterior."""
    from . import session
    registration = _registration(table,_real(wavelength_nm),side)
    device = dict(registration["geometry"],wavelength_nm=wavelength_nm,
                  incident_n=registration["incident_n"],substrate_n=registration["substrate_n"])
    materials = registration["materials"]
    layers = [dict(layer,indices=[[materials[name] for name in row] for row in layer["indices"]])
              for layer in device["layers"]]
    if side=="T":
        layers.reverse()
        device["incident_n"],device["substrate_n"] = device["substrate_n"],device["incident_n"]
    if not nodes:
        raise ValueError("give a transverse quadrature")
    records = []
    with session() as run:
        for node in nodes:
            x,y = map(_real,node["K"])
            if _real(node["weight_K2"])<=0:
                raise ValueError("positive dimensionless transverse area required")
            fields,through = [],[]
            for h in registration["harmonics"]:
                result = run(dict(device,task="crossed",layers=layers,harmonics=h,
                                  incident_K=[x,y]))["result"]
                fields.append([r for r in result["tangential_fields"] if r["side"]=="R"])
                if both:
                    through.append([r for r in result["tangential_fields"] if r["side"]=="T"])
            records.append(dict(K=[x,y],weight_K2=node["weight_K2"],q=result["incident_q"],
                                reflected=fields,**({"transmitted":through} if both else {})))
    return json.loads(json.dumps(dict(schema="os-photonics/weyl/1",source=table["source"],
                                      registration=registration,nodes=records),allow_nan=False))


def _weyl(np,bank,table,wave,side,host,xyz,points,tol_e,tol_h,through=False):
    if (bank["schema"]!="os-photonics/weyl/1" or not bank["nodes"]
            or bank["registration"]!=_registration(table,wave,side)):
        raise ValueError("return spectrum does not match the requested device and face")
    k = 2*math.pi/wave
    kernel = np.zeros((2,len(points),6,len(xyz)*3),complex)
    evidence = []
    # Local +z points into the stack. Magnetic field is axial under z reflection.
    transform = np.array([1,1,-1,-1,-1,1]) if side=="T" else np.ones(6)
    for node in bank["nodes"]:
        x,y = node["K"]
        q = complex(*node["q"])
        v = np.array([x,y,q])
        projection = (np.eye(3)-np.outer(v,v)/host**2)[:2]*transform[:3]
        source = (1j*node["weight_K2"]/(8*math.pi**2*q)
                  *np.exp(-1j*k*((xyz*[1,1,-1])@v)))
        for i,axis in enumerate(projection):
            drive = [1-i,i]
            key = "transmitted" if through else "reflected"
            if key not in node:
                raise ValueError("rebuild both return banks with both=True")
            fields = np.array([[_field(level,"T" if through else "R",drive,wave,p) for p in points]
                               for level in node[key]]).reshape(2,len(points),6)*transform
            de,dh = [float(np.linalg.norm(part,axis=1).max())
                     for part in np.split(fields[1]-fields[0],2,axis=1)]
            evidence.append(dict(K=[x,y],axis="xy"[i],change_V_m=de,change_A_m=dh,
                                 status="within_tolerance" if de<=tol_e and dh<=tol_h else "unresolved"))
            kernel += fields[...,None]*np.outer(source,axis).ravel()
    return kernel,evidence


def scatter(table, *, wavelength_nm, beams, side, cells, pitch_nm, points_nm,
            tolerance_V_m, tolerance_A_m, tolerance_W, return_pupil=None, include_incident=False, return_bank=None):
    """Drive a finite passive cluster from outgoing orders in a prescribed exterior."""
    try:
        import numpy as np
    except ImportError:
        return dict(status="missing_dependency",requires=["numpy"])
    if (not beams or not cells or not points_nm or _real(pitch_nm)<=0 or _real(wavelength_nm)<=0
            or side not in ("R","T") or _real(tolerance_W)<0):
        raise ValueError("expected beams, cells, probes, side, pitch, wavelength and tolerance")
    return _couple(np,table,wavelength_nm,beams,
                   {side:dict(cells=cells,pitch_nm=pitch_nm,points_nm=points_nm,return_bank=return_bank)},
                   tolerance_V_m,tolerance_A_m,tolerance_W,include_incident,return_pupil)


def bilateral(table, *, wavelength_nm, beams, front, rear, tolerance_V_m, tolerance_A_m, tolerance_W):
    """Couple both exterior clusters with reflected and transmitted Weyl spectra."""
    import numpy as np
    for face in (front,rear):
        if (set(face)!={"cells","pitch_nm","points_nm","return_bank"} or not face["cells"]
                or not face["points_nm"] or _real(face["pitch_nm"])<=0 or not face["return_bank"]):
            raise ValueError("each face needs cells, pitch_nm, points_nm and return_bank")
    if not beams or _real(wavelength_nm)<=0 or _real(tolerance_W)<0:
        raise ValueError("expected beams, wavelength and tolerance")
    return _couple(np,table,wavelength_nm,beams,dict(R=front,T=rear),
                   tolerance_V_m,tolerance_A_m,tolerance_W,True,None)


def detect(table, *, front, rear, calibration, tolerance_A, **settings):
    """Map bilateral dipole absorption to two calibrated detector channels."""
    return _detect(bilateral,table,front=front,rear=rear,calibration=calibration,
                   tolerance_A=tolerance_A,**settings)


def _detect(solve,table,*,front,rear,calibration,tolerance_A,**settings):
    wave = settings["wavelength_nm"]
    if (not isinstance(calibration["source"],str) or not calibration["source"].strip()
            or calibration["kind"] not in ("synthetic","measured","fitted")
            or calibration["wavelength_nm"]!=wave or _real(tolerance_A)<0):
        raise ValueError("require attributed calibration at the optical wavelength and tolerance_A")
    channels = [calibration[key] for key in ("positive","negative")]
    for channel in channels:
        if _real(channel["dark_A"])<0 or _real(channel["limit_A"])<=0:
            raise ValueError("expected nonnegative dark and positive current limit")
    factors = []
    for side,face in (("R",front),("T",rear)):
        rows = calibration[side]
        if len(rows)!=len(face["cells"]):
            raise ValueError("one calibration row per cell on each face")
        for row,cell in zip(rows,face["cells"]):
            a,b = map(_real,row["collection"])
            gain = _real(row["A_per_absorbed_W"])
            if row["center_nm"]!=cell["center_nm"] or min(a,b,gain)<0 or a+b>1:
                raise ValueError("match cell coordinates and passive collection fractions")
            factors.append((a*gain,b*gain))
    result = solve(table,front=front,rear=rear,**settings)
    record = dict(optical=result,calibration=calibration,tolerance_A=tolerance_A)
    if "faces" not in result:
        return dict(record,status="unresolved",readings=None)

    def read(key):
        watts = [w for side in ("R","T") for w in result["faces"][side][key]]
        p,m = [channel["dark_A"]+math.fsum(w*g[i] for w,g in zip(watts,factors))
               for i,channel in enumerate(channels)]
        return dict(positive_A=p,negative_A=m,difference_A=p-m,sum_A=p+m)

    fine,coarse = read("cell_absorbed_W"),read("coarse_cell_absorbed_W")
    delta = {k:abs(fine[k]-coarse[k]) for k in fine}
    def overload(values):
        return [values[k]>channel["limit_A"] for k,channel in
                zip(("positive_A","negative_A"),channels)]
    flags = overload(fine)
    ok = (result["status"]=="within_tolerance" and max(delta.values())<=tolerance_A
          and flags==overload(coarse))
    return dict(record,status=("overload" if any(flags) else "within_tolerance") if ok else "unresolved",
                readings=fine,coarse=coarse,harmonic_change=delta,overload=flags)


def band(table, *, lines, positive, negative, tolerance_A, tolerance_V_m, tolerance_A_m, tolerance_W):
    """Combine mutually incoherent wavelengths incident on the same split detector."""
    return _band(bilateral,table,lines=lines,positive=positive,negative=negative,
                 tolerance_A=tolerance_A,tolerance_V_m=tolerance_V_m,
                 tolerance_A_m=tolerance_A_m,tolerance_W=tolerance_W)


def _band(solve,table,*,lines,positive,negative,tolerance_A,tolerance_V_m,tolerance_A_m,tolerance_W):
    if not lines or _real(tolerance_A)<0:
        raise ValueError("require spectral lines and nonnegative current tolerance")
    contacts = {"positive":positive,"negative":negative}
    for contact in contacts.values():
        if _real(contact["dark_A"])<0 or _real(contact["limit_A"])<=0:
            raise ValueError("expected nonnegative dark and positive current limit")
    settings = dict(tolerance_V_m=tolerance_V_m,tolerance_A_m=tolerance_A_m,
                    tolerance_W=tolerance_W,tolerance_A=tolerance_A)
    signal_only = {name:dict(contact,dark_A=0) for name,contact in contacts.items()}
    results = []
    seen = set()
    for line in lines:
        wave = _real(line["wavelength_nm"])
        if wave in seen or contacts.keys() & line["calibration"].keys():
            raise ValueError("group coherent beams by wavelength and supply contacts once")
        seen.add(wave)
        layout = [(line[key]["pitch_nm"],[c["center_nm"] for c in line[key]["cells"]])
                  for key in ("front","rear")]
        if results and layout!=first:
            raise ValueError("spectral lines must use the same detector geometry")
        first = layout
        job = dict(line,calibration=dict(line["calibration"],**signal_only))
        results.append(_detect(solve,table,**job,**settings))
    record = dict(lines=results,settings=settings,**contacts)
    if any(r["readings"] is None for r in results):
        return dict(record,status="unresolved",readings=None,coarse=None)

    def totals(key):
        p,m = [math.fsum([contact["dark_A"]]+[r[key][name+"_A"] for r in results])
               for name,contact in contacts.items()]
        return dict(positive_A=p,negative_A=m,difference_A=p-m,sum_A=p+m)

    def overload(values):
        return [values[name+"_A"]>contact["limit_A"] for name,contact in contacts.items()]

    fine,coarse = totals("readings"),totals("coarse")
    changes = {k:abs(fine[k]-coarse[k]) for k in fine}
    flags = overload(fine)
    resolved = (all(r["status"]!="unresolved" for r in results)
                and max(changes.values())<=tolerance_A and flags==overload(coarse))
    status = ("overload" if any(flags) else "within_tolerance") if resolved else "unresolved"
    return dict(record,status=status,readings=fine,coarse=coarse,harmonic_change=changes,overload=flags)


def _coefficients(row,error):
    """Ranges of a, b, a-b and a+b over the passive collection polygon."""
    a,b = row["collection"]
    da,db = map(_real,error.get("collection",[0,0]))
    if min(da,db)<0:
        raise ValueError("collection errors must be nonnegative radii")
    x,y = max(0,a-da),max(0,b-db)
    # Each largest feasible coordinate occurs at the other coordinate's minimum.
    u,v = min(a+da,1-y),min(b+db,1-x)
    return zip((a,b,a-b,a+b),(x,y,x-v,x+y),(u,v,u-y,min(1,u+v)))


def calibrate(readout, *, source, kind, positive_A, negative_A, lines):
    """Propagate gain, passive collection and dark errors on a saved band solve."""
    if (not isinstance(source,str) or not source.strip()
            or kind not in ("synthetic","measured","fitted") or "bounds" in readout
            or len(lines)!=len(readout["lines"])):
        raise ValueError("require attributed errors registered to the original spectral solve")
    if readout["readings"] is None:
        return readout
    contacts = [readout[key] for key in ("positive","negative")]
    for radius,contact in zip((positive_A,negative_A),contacts):
        if not 0<=_real(radius)<=contact["dark_A"]:
            raise ValueError("dark current interval crosses zero or invalid radius")
    keys = ("positive_A","negative_A","difference_A","sum_A")
    bounds, contributions = {}, {}
    states = []
    for level,field in (("readings","cell_absorbed_W"),("coarse","coarse_cell_absorbed_W")):
        total = positive_A+negative_A
        dark = [positive_A,negative_A,total,total]
        terms = {name:[[] for _ in keys] for name in ("gain","collection","joint")}
        for errors,line in zip(lines,readout["lines"]):
            calibration = line["calibration"]
            if errors["wavelength_nm"]!=calibration["wavelength_nm"]:
                raise ValueError("register errors in wavelength order")
            for side in "RT":
                watts = line["optical"]["faces"][side][field]
                if len(errors[side])!=len(watts):
                    raise ValueError("require one responsivity error per cell")
                for error,row,w in zip(errors[side],calibration[side],watts):
                    radius = _real(error["A_per_absorbed_W"])
                    if error["center_nm"]!=row["center_nm"] or not 0<=radius<=row["A_per_absorbed_W"]:
                        raise ValueError("register cell and keep responsivity nonnegative")
                    gain = row["A_per_absorbed_W"]
                    for i,(nominal,low,high) in enumerate(_coefficients(row,error)):
                        # Shared gain. Negative difference flips the extremizing endpoint.
                        g = radius*abs(nominal)
                        lo,hi = gain*(low-nominal),gain*(high-nominal)
                        terms["gain"][i].append((-w*g,w*g))
                        terms["collection"][i].append((w*lo,w*hi))
                        terms["joint"][i].append((w*(lo-radius*abs(low)),w*(hi+radius*abs(high))))
        intervals = bounds[level] = {}
        offsets = contributions[level] = {}
        for i,key in enumerate(keys):
            sources = offsets[key] = dict(dark=[-dark[i],dark[i]])
            for name,rows in terms.items():
                sources[name] = [math.fsum(col) for col in zip(*rows[i])]
            intervals[key] = [math.fsum((readout[level][key],d,j))
                              for d,j in zip(sources["dark"],sources["joint"])]
        def exceeds(i):
            return any(intervals[key][i]>contact["limit_A"] for key,contact in zip(keys,contacts))
        states.append("overload" if exceeds(0) else "unresolved" if exceeds(1) else "within_tolerance")
    status = states[0] if states[0]==states[1] and readout["status"]!="unresolved" else "unresolved"
    errors = dict(source=source,kind=kind,positive_A=positive_A,negative_A=negative_A,lines=lines)
    return dict(readout,status=status,bounds=bounds,offsets_A=contributions,errors=errors)


def _prepare(np,table,wavelength_nm,beams,side,tolerance_V_m,tolerance_A_m,include_incident,
             cells,pitch_nm,points_nm,return_bank):
    from .focus_scatter import _cluster
    host = table["knots"][0]["input"].get("incident_n" if side=="R" else "substrate_n",1)
    k = 2*math.pi/wavelength_nm
    xyz,inv,matrix = _cluster(np,cells,pitch_nm,k,host)
    # Convert outward distance to laboratory z, including both tensor indices.
    orientation = np.array([1,1,-1 if side=="R" else 1])
    sign = np.tile(orientation,len(cells))
    matrix *= sign[:,None]*sign
    points = [c["center_nm"] for c in cells]+list(points_nm)
    runs = [read_grid(table,wavelength_nm=wavelength_nm,side=side,points_nm=points,
                      tolerance_V_m=tolerance_V_m,tolerance_A_m=tolerance_A_m,**beam)
            for beam in beams]
    checks = [{k:v for k,v in run.items() if k!="samples"} for run in runs]
    if any(not run["samples"] for run in runs):
        return dict(checks=checks,fields=None)

    def drive(prefix):
        fields = np.array([[[complex(*z) for key in ("E_V_m","H_A_m") for z in s[prefix+key]]
                            for s in run["samples"]] for run in runs])
        return fields.sum(axis=0)

    # Peak E in V/m. Divide by k0_SI squared to undo the area scaling.
    impedance = 376.730313
    fields = np.stack([drive("coarse_"),drive("")])
    if type(include_incident)!=bool or (include_incident and side!="R"):
        raise ValueError("incident field is only available on the front side")
    if include_incident:
        positions = np.asarray(points)*orientation
        for beam in beams:
            theta = math.radians(beam["angle_deg"])
            phi = math.radians(beam.get("azimuth_deg",0))
            s = np.array([-math.sin(phi),math.cos(phi),0.])
            d = np.array([math.cos(phi)*math.sin(theta),math.sin(phi)*math.sin(theta),math.cos(theta)])
            a,b = (complex(*z) for z in beam["ps_V_m"])
            e = a*np.cross(s,d)+b*s
            wave = np.r_[e,host*np.cross(d,e)/impedance]
            fields += np.exp(1j*k*host*(positions@d))[:,None]*wave
    return dict(host=host,xyz=xyz,inv=inv,matrix=matrix,fields=fields,checks=checks,
                points=points,orientation=orientation)


def _observe(np,k,host,xyz,pitch_nm,points_nm,orientation,fields,returned,p,tolerance_V_m,tolerance_A_m):
    impedance = 376.730313
    ok = True
    samples = []
    pairs = lambda v: [[float(z.real),float(z.imag)] for z in v]
    for j,point in enumerate(points_nm):
        r = (np.asarray(point)-xyz)*orientation
        if np.any(np.max(abs(r),axis=1)<=pitch_nm/2):
            raise ValueError("probe on or inside a dipole cube")
        distance = np.linalg.norm(r,axis=1)
        u = r/distance[:,None]
        t = host*k*distance
        g = np.exp(1j*t)/(4*math.pi*k*distance)
        h = (1j*t-1)/t**2
        e = np.sum((g*(1+h))[:,None]*p
                   -(g*(1+3*h))[:,None]*u*np.sum(u*p,axis=2,keepdims=True),axis=1)
        b = np.sum((g*(host/impedance)*(1+1j/t))[:,None]*np.cross(u,p),axis=1)
        base = fields[:,j+len(xyz)]
        echo = returned[:,j+len(xyz)]
        e += echo[:,:3]
        b += echo[:,3:]
        total = base+np.column_stack((e,b))
        de,dh = [float(np.linalg.norm(v[1]-v[0])) for v in (total[:,:3],total[:,3:])]
        ok = ok and de<=tolerance_V_m and dh<=tolerance_A_m
        samples.append(dict(point_nm=point,scattered_E_V_m=pairs(e[1]),scattered_H_A_m=pairs(b[1]),
                            E_V_m=pairs(total[1,:3]),H_A_m=pairs(total[1,3:]),
                            change_V_m=de,change_A_m=dh))
    return samples,ok


def _couple(np,table,wave,beams,faces,te,th,tw,include_incident,pupil):
    blocks = {}
    checks = []
    count = 0
    for side,face in faces.items():
        block = _prepare(np,table,wave,beams,side,te,th,include_incident if side=="R" or len(faces)==1
                         else False,**face)
        checks.extend(block["checks"])
        if block["fields"] is None:
            return dict(status="unresolved",checks=checks,samples=[],cell_absorbed_W=None)
        n = len(block["xyz"])
        block["cols"] = slice(3*count,3*(count+n))
        count += n
        blocks[side] = block

    k = 2*math.pi/wave
    factor = .5/376.730313/(k*1e9)**2
    rhs = np.empty((2,3*count),complex)
    matrix = np.zeros((3*count,3*count),complex)
    interaction = np.zeros((2,3*count,3*count),complex)
    evidence = []
    extra = {"include_incident":True} if include_incident else {}
    if pupil is not None:
        if "R" not in faces or faces["R"]["return_bank"] is not None:
            raise ValueError("choose a front pupil or a single return bank")
        extra["return_solid_angle_sr"] = sum(n["weight_sr"] for n in pupil)
    for target,b in blocks.items():
        rows = b["cols"]
        n = len(b["xyz"])
        matrix[rows,rows] = b["matrix"]
        rhs[:,rows] = b["fields"][:,:n,:3].reshape(2,-1)
        b["kernels"] = {}
        for source,a in blocks.items():
            bank = faces[source]["return_bank"]
            args = (table,wave,a["host"],a["xyz"],b["points"])
            if pupil is not None:
                kernel,ev = _feedback(np,*args,pupil,te,th)
            elif bank is not None:
                kernel,ev = _weyl(np,bank,table,wave,source,*args[2:],te,th,through=source!=target)
                a["area"] = sum(node["weight_K2"] for node in bank["nodes"])
            else:
                continue
            evidence.extend(dict(row,source_side=source,target_side=target) for row in ev)
            if kernel is None or any(r["status"]!="within_tolerance" for r in ev):
                return dict(status="unresolved",checks=checks,return_checks=evidence,
                            samples=[],cell_absorbed_W=None)
            interaction[:,rows,a["cols"]] = kernel[:,:n,:3].reshape(2,3*n,-1)
            b["kernels"][source] = kernel

    moments = np.stack([np.linalg.solve(matrix-g,f) for g,f in zip(interaction,rhs)])
    if evidence:
        extra["return_checks"] = evidence
    ok = all(r["status"]=="within_tolerance" for r in checks)
    reports = {}
    totals = np.zeros((2,4))
    change = 0.
    for side,b in blocks.items():
        cols = b["cols"]
        xyz = b["xyz"]
        m = moments[:,cols]
        p = m.reshape(2,-1,3)
        returned = np.zeros_like(b["fields"])
        for source,kernel in b["kernels"].items():
            returned += np.einsum("lijk,lk->lij",kernel,moments[:,blocks[source]["cols"]])
        absorbed = -factor*b["inv"].imag*np.sum(abs(p)**2,axis=2)
        extracted = factor*np.sum((rhs[:,cols].conj()*m).imag,axis=1)
        radiative = -b["matrix"].imag.copy()
        np.fill_diagonal(radiative,b["host"]/(6*math.pi))
        emitted = factor*np.sum((m.conj()*(m@radiative)).real,axis=1)
        correction = factor*np.sum((p.conj()*returned[:,:len(xyz),:3]).imag,axis=(1,2))
        work = np.column_stack((absorbed.sum(axis=1),extracted,emitted,correction))
        totals += work
        change = max(change,float(np.max(abs(np.diff(np.column_stack((absorbed,work[:,1:])),axis=0)))))
        face = faces[side]
        samples,good = _observe(np,k,b["host"],xyz,face["pitch_nm"],face["points_nm"],
                                b["orientation"],b["fields"],returned,p,te,th)
        ok = ok and good
        report = dict(side=side,samples=samples,host_n=b["host"],cell_absorbed_W=absorbed[1].tolist(),
                      coarse_cell_absorbed_W=absorbed[0].tolist(),
                      extracted_W=float(extracted[1]),radiated_host_W=float(emitted[1]),
                      balance_error_W=float(extracted[1]-emitted[1]-correction[1]-sum(absorbed[1])))
        if evidence:
            report["return_work_W"] = float(correction[1])
        if "area" in b:
            report["return_area_K2"] = b["area"]
        reports[side] = report
    if len(faces)==1:
        extra.update(reports[side])
    else:
        change = max(change,float(np.max(abs(totals[1]-totals[0]))))
        loss,drive,host,echo = totals[1]
        extra.update(faces=reports,absorbed_W=float(loss),extracted_W=float(drive),
                     radiated_host_W=float(host),return_work_W=float(echo),
                     balance_error_W=float(drive-host-echo-loss))
    return dict(status="within_tolerance" if ok and change<=tw else "unresolved",
                checks=checks,wavelength_nm=wave,source=table["source"],
                grating_rescattering=bool(evidence),harmonic_change_W=change,**extra)


if __name__=="__main__":
    with open(sys.argv[1],encoding="utf8") as f:
        json.dump(read(json.load(f),**json.load(sys.stdin)),sys.stdout,allow_nan=False)
