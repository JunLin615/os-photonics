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
    if any(k in c for k in ("cells","pitch_nm","na_edges","receivers")) or c.get("near_nm"):
        raise ValueError("columns use automatic film probes without dipoles or far ports")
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
    return cases,dict(status="computed" if ok else "quadrature_unresolved",
                      window_absorbed_W=absorbed.tolist(),columns=outputs),heat
