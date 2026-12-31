"""Local planar columns of a slowly varying stack, in a fixed bench frame."""
from .focus_feedback import deform
from .focus_loss import solve


def mesh(parts,grid):
    count = grid["shape"][0]*grid["shape"][1]
    columns = [[] for _ in range(count)]
    area = grid["spacing_m"][0]*grid["spacing_m"][1]
    for j,(ids,centers,volumes) in enumerate(parts):
        for i,p,volume in zip(ids,centers,volumes):
            columns[i%count].append((j,int(i),p,float(volume/area*1e9)))
    for rows in columns:
        rows.sort(key=lambda r:-r[2][2])
    return columns


def bend(np,columns,grid,state,reference_K,mechanics):
    """Sample the vertical displacement at every slice interface."""
    surfaces = []
    for rows in columns:
        x,y,_ = rows[0][2]
        for z in -np.cumsum([0]+[d for _,_,_,d in rows]):
            surfaces.append([x,y,z])
    points = np.asarray(surfaces)*1e-9
    shift = np.zeros(len(points))
    report = {}
    if mechanics is not None:
        from .focus_solid import _thermal
        body,result,nodal = _thermal(grid,state,reference_K,**mechanics)
        if body.get("order",1)!=1 or body.get("frame")!="bench":
            raise ValueError("require linear bench tetrahedra")
        xyz = np.array(body["nodes_m"])
        motion = np.array(result["displacement_m"])
        found = np.zeros(len(points),bool)
        for tet in body["tetrahedra"]:
            v = xyz[tet]
            basis = (v[1:]-v[0]).T
            coord = np.linalg.solve(basis,(points-v[0]).T).T
            weights = np.column_stack([1-coord.sum(axis=1),coord])
            inside = weights.min(axis=1)>=-1e-10
            dz = weights[inside]@motion[tet,2]
            if np.any(found[inside] & (abs(shift[inside]-dz)>mechanics["tolerance_m"])):
                raise ValueError("ambiguous face displacement")
            shift[inside] = dz
            found |= inside
        if not found.all():
            raise ValueError("solid misses a film interface sample")
        report = dict(solid=body,result=result,nodal_K=nodal.tolist())
    return shift.reshape(len(columns),-1)*1e9,report


def translated(pupil,dz):
    # Keep the physical waist fixed when changing the phase reference plane.
    modes = []
    for term in pupil.get("modes",[dict(amplitude=[1,0])]):
        x,y,z = term.get("offset_nm",[0,0,0])
        modes.append(dict(term,offset_nm=[x,y,z-float(dz)]))
    return dict(pupil,modes=modes)


def line(np,c,laws,state,reference_K,columns,shift,grid):
    if any(k in c for k in ("cells","pitch_nm","na_edges")) or c.get("near_nm"):
        raise ValueError("columns use automatic film probes without dipoles or annuli")
    c = c.copy()
    receivers = c.pop("receivers",None)
    if receivers is not None and not receivers:
        raise ValueError("supply nonempty receivers")
    heat = np.zeros_like(state)
    area = grid["spacing_m"][0]*grid["spacing_m"][1]
    absorbed = np.zeros(len(laws))
    cases,outputs = [],[]
    for rows,dz in zip(columns,shift):
        slices,slopes,rises,points = [],[],[],[]
        depth = 0.
        for i,(j,idx,(x,y,_),d) in enumerate(rows):
            thick = float(d+dz[i]-dz[i+1])
            if thick<=0:
                raise ValueError("folded film column")
            slices.append(dict(c["support_layers"][j],thickness_nm=thick))
            slopes.append(laws[j])
            rises.append(float(state[idx]-reference_K))
            points.append([x,y,-depth-thick/2])
            depth += thick
        if any(spec["side"]=="rear" for spec in receivers or []):
            points.append([x,y,-depth])
        current = deform(dict(c,support_layers=slices,near_nm=[[x,y,0.],*points],
                              glass_pupil=translated(c["glass_pupil"],dz[-1])),slopes,rises)
        result = solve(**current)
        for (j,idx,_,_),layer,probe in zip(rows,slices,result["rows"][1:]):
            watts = area*layer["thickness_nm"]*1e-9*probe["density_W_m3"]
            heat[idx] += watts*laws[j].get("heat_fraction",1)
            absorbed[j] += watts
        cases.append(current)
        outputs.append(result)
    ok = all(r["status"]=="computed" for r in outputs)
    result = dict(window_absorbed_W=absorbed.tolist(),columns=outputs)
    if receivers:
        readings = [receive(np,c,spec,shift,area,outputs) for spec in receivers]
        result["receivers"] = readings
        ok = ok and all(r["status"]=="computed" for r in readings)
    result["status"] = "computed" if ok else "quadrature_unresolved"
    return cases,result,heat


def receive(np,c,spec,shift,area,outputs):
    """Symmetric power overlap with an outward one watt test mode."""
    if spec["side"] not in ("front","rear") or set(spec)-{"side","na","inner_na","modes","jones"}:
        raise ValueError("local film receivers require front or rear modes")
    rear = spec["side"]=="rear"
    sign = -1 if rear else 1
    host = c["rear_n"] if rear else c.get("host_n",1)
    wave = c["wavelength_nm"]
    pupil = {k:v for k,v in spec.items() if k not in ("side","jones")}
    for key in ("radial","azimuth"):
        if key in c["glass_pupil"]:
            pupil[key] = c["glass_pupil"][key]
    if rear and "modes" in pupil:
        # Mirror the forward auxiliary beam across the reference plane.
        pupil["modes"] = [dict(m,offset_nm=[x,y,-z]) for m in pupil["modes"]
                          for x,y,z in [m.get("offset_nm",[0,0,0])]]

    def tangential(row):
        return np.array([[complex(*v) for v in row[key][:2]] for key in ("E","Z0H")])

    def flux(a,b):
        return a[0]*b[1]-a[1]*b[0]

    parts = []
    ok = True
    for dz,signal in zip(shift,outputs):
        face = signal["rows"][-1 if rear else 0]
        x,y,_ = face["point_nm"]
        # Sample directly at the entrance to a homogeneous auxiliary slab.
        def beam(jones,profile,height):
            return solve(source=c["source"],wavelength_nm=wave,host_n=host,rear_n=host,
                         support_layers=[dict(thickness_nm=wave,n=host)],
                         jones=jones,near_nm=[[x,y,-wave]],
                         glass_pupil=translated(profile,height),
                         tolerance=c.get("tolerance",1e-6))
        mode = beam(spec["jones"],dict(pupil,power_W=1.),-dz[-1] if rear else dz[0])
        ok = ok and mode["status"]=="computed"
        field = tangential(face)
        if rear:
            incident = beam(c["jones"],c["glass_pupil"],dz[-1])
            ok = ok and incident["status"]=="computed"
            field -= tangential(incident["rows"][0])
        e,h = field
        u,v = tangential(mode["rows"][0]).conj()
        scale = (signal["reference_W_m2"]*mode["reference_W_m2"])**.5
        # Under z reflection tangential H and the outward normal both flip.
        parts.append(area*scale*(flux(e,v)+sign*flux(u,h))/2)
    total = sum(parts)
    def pair(z):
        return [float(z.real),float(z.imag)]
    return dict(mode=spec,status="computed" if ok else "quadrature_unresolved",
                column_sqrt_W=[pair(z) for z in parts],total_sqrt_W=pair(total),
                total_W=float(abs(total)**2))
