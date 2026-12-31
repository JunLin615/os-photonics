"""Local isotropic surface currents on finite, coherently illuminated patches."""
from math import fsum
from .aperture_patches import solve as propagate
from .finite_aperture import _number, _pair


def solve(*, screens, plane, **path):
    """Replace conductive sheets by their normal-incidence two-port coefficients."""
    optics, sheets = [], []
    for i,screen in enumerate(screens):
        if "sheet" not in screen:
            optics.append(screen)
            continue
        geometry = screen.copy()
        sheet = geometry.pop("sheet")
        if (set(geometry)-{"frame","shape","dx_nm","dy_nm","subcells"}
                or not isinstance(sheet["source"],str) or not sheet["source"].strip()
                or sheet["kind"] not in ("synthetic","measured","fitted")
                or sheet["wavelength_nm"]!=plane["wavelength_nm"]
                or not _pair(sheet["admittance_S"]) or sheet["admittance_S"][0]<0
                or not _number(sheet["heat_fraction"]) or not 0<=sheet["heat_fraction"]<=1):
            raise ValueError("require attributed passive sheet and heat fraction at this wavelength")
        y = complex(*sheet["admittance_S"])
        z = 376.730313/plane.get("n",1)
        t = 2/(2+z*y)
        r = -z*y/(2+z*y)
        optics.append(dict(geometry,r=[r.real,r.imag],t=[t.real,t.imag]))
        sheets.append((i,sheet,t))
    if not sheets:
        raise ValueError("supply at least one conductive upstream sheet")
    result = propagate(plane=plane,screens=optics,**path)
    records = []
    for i,sheet,t in sheets:
        f,b = result["incident_front"][i],result["incident_back"][i]
        geometry = screens[i]
        frame = geometry["frame"]
        dx,dy = geometry["dx_nm"],geometry["dy_nm"]
        rows,cols = geometry["shape"]
        points,watts = [],[]
        for j in range(rows):
            for k in range(cols):
                e2 = fsum(abs(t*sum(complex(*p[axis][j][k])*p["field_unit_v_m"]
                                    for p in (f,b)))**2 for axis in ("ex","ey"))
                watts.append(.5*sheet["admittance_S"][0]*e2*dx*dy*1e-18)
                points.append([(o+k*dx*u+j*dy*v)*1e-9 for o,u,v in
                               zip(frame["origin_nm"],frame["u"],frame["v"])])
        edges = [[a*length*1e-9 for a in frame[key]] for key,length in (("u",dx),("v",dy))]
        heat = [w*sheet["heat_fraction"] for w in watts]
        transfer = dict(source=sheet["source"],frame="bench",points_m=points,
                        power_W=heat,total_W=fsum(heat),cell_edges_m=edges)
        record = dict(index=i,sheet=sheet,absorbed_W=fsum(watts),pixel_absorbed_W=watts,
                      nonthermal_W=fsum(watts)-fsum(heat),
                      heat=transfer if result["status"]=="converged" else None)
        if "radiation" in result:
            loss = result["radiation"]["upstream"][i]["signed_loss_W"]
            record["loss_minus_absorbed_W"] = loss-fsum(watts)
        records.append(record)
    return dict(status=result["status"],optical=result,sheets=records)


def angular(*, front, frame, sheet, back=None, tolerance_V_m, max_iterations):
    """Self-consistent periodic surface current, peak tangential phasors on a shared grid."""
    result = stack(front=front,frame=frame,sheets=[sheet],gaps_nm=[],back=back,
                 tolerance_V_m=tolerance_V_m,max_iterations=max_iterations)
    return result["layers"][0] if "layers" in result else result


def stack(*, front, frame, sheets, gaps_nm, back=None, media_n=None, tolerance_V_m, max_iterations):
    """Solve all parallel periodic sheet currents between transparent media."""
    try:
        import numpy as np
        from scipy.sparse.linalg import LinearOperator, gmres
    except ImportError as exc:
        return dict(status="missing_dependency",package=exc.name)
    from .aperture_path import _basis

    u,v,normal = _basis(frame)
    dx,dy,wave,n = (front["dx_nm"],front["dy_nm"],front["wavelength_nm"],front.get("n",1))
    if (not sheets or len(gaps_nm)!=len(sheets)-1
            or not all(_number(x) and x>0 for x in (dx,dy,wave,n,tolerance_V_m,*gaps_nm))
            or type(max_iterations)!=int or max_iterations<1):
        raise ValueError("require positive settings and one positive gap between adjacent sheets")

    if media_n is not None and (len(media_n)!=len(sheets)+1 or media_n[0]!=n
            or any(not _number(x) or x<=0 for x in media_n)):
        raise ValueError("supply one positive index per medium, starting with front n")

    def unpack(data):
        a = np.asarray(data)
        if a.dtype.kind not in "iuf" or a.shape[-1:]!=(2,) or not np.isfinite(a).all():
            raise ValueError("expected real-imaginary pairs")
        return a[...,0]+1j*a[...,1]

    def field(p,index):
        if ((p["dx_nm"],p["dy_nm"],p["wavelength_nm"],p.get("n",1))!=(dx,dy,wave,index)
                or not _number(p["field_unit_v_m"]) or p["field_unit_v_m"]<=0):
            raise ValueError("match both illumination grids and give positive field units")
        return unpack([p["ex"],p["ey"]])*p["field_unit_v_m"]

    f = field(front,n)
    b = np.zeros_like(f) if back is None else field(back,n if media_n is None else media_n[-1])
    if f.ndim!=3 or not f.size or b.shape!=f.shape:
        raise ValueError("require aligned vector fields")
    ys = []
    for sheet in sheets:
        y = unpack(sheet["admittance_S"])
        fraction = sheet["heat_fraction"]
        if (not isinstance(sheet["source"],str) or not sheet["source"].strip()
                or sheet["kind"] not in ("synthetic","measured","fitted")
                or sheet["wavelength_nm"]!=wave or not _number(fraction) or not 0<=fraction<=1
                or y.shape not in ((),f.shape[1:]) or np.any(y.real<0)):
            raise ValueError("require attributed passive admittance and heat fraction")
        ys.append(np.broadcast_to(y,f.shape[1:]))
    admittance = np.array(ys)[:,None]
    _,ny,nx = f.shape
    k = np.array(np.meshgrid(np.fft.fftfreq(nx,dx)*wave/n,np.fft.fftfreq(ny,dy)*wave/n))
    q = np.sqrt(1.-np.sum(k*k,axis=0)+0j)
    if np.any(q==0):
        raise ValueError("grazing Fourier bin, change cell period")
    z = 376.730313/n

    def response(a,inverse):
        # Y maps E to (Hv,-Hu). TE/TM eigenvalues q/Z and 1/(Z q).
        spectrum = np.fft.fft2(a)
        longitudinal = k*np.sum(k*spectrum,axis=-3,keepdims=True)
        result = z*(spectrum-longitudinal)/q if inverse else (q*spectrum+longitudinal/q)/z
        return result

    shape = (len(sheets),*f.shape)
    if media_n is not None:
        # Unknowns in V/m are E at every sheet and both incoming waves
        # within each gap. Scaling the magnetic jump by Z0 gives V/m.
        k0 = k*n
        indices = np.asarray(media_n)[:,None,None]
        axial = np.sqrt(indices**2-np.sum(k0*k0,axis=0)+0j)
        if np.any(axial==0):
            raise ValueError("grazing Fourier bin in a plate medium")
        phases = np.exp(2j*np.pi*np.asarray(gaps_nm)[:,None,None]*axial[1:-1]/wave)[:,None]
        vacuum_z = 376.730313

        def magnetic(a,h):
            spectrum = np.fft.fft2(a)
            longitudinal = k0*np.sum(k0*spectrum,axis=-3,keepdims=True)
            return np.fft.ifft2(h*spectrum+longitudinal/h)

        def unpack_waves(flat,left,right):
            waves = flat.reshape((-1,*f.shape))
            count = len(sheets)
            plus = np.concatenate((left[None],waves[count:2*count-1]))
            minus = np.concatenate((waves[2*count-1:],right[None]))
            return waves[:count],plus,minus

        def equations(flat,left,right):
            e,plus,minus = unpack_waves(flat,left,right)
            jump = (magnetic(e-2*plus,axial[:-1,None])+magnetic(e-2*minus,axial[1:,None])
                    +vacuum_z*admittance*e)
            def propagate(a):
                return np.fft.ifft2(phases*np.fft.fft2(a))
            return np.concatenate((jump,plus[1:]-propagate(e[:-1]-minus[:-1]),
                                   minus[:-1]-propagate(e[1:]-plus[1:]))).ravel()

        zero = np.zeros_like(f)
        drive = -equations(np.zeros((3*len(sheets)-2)*f.size,complex),f,b)
        def apply(flat):
            return equations(flat,zero,zero)
    else:
        phases = [np.exp(2j*np.pi*n*d*q/wave) for d in gaps_nm]

        def incoming(left,right,radiated):
            # Sweep once each way, excluding the local sheet's own emission.
            plus,minus = np.empty_like(radiated),np.empty_like(radiated)
            plus[0],minus[-1] = left,right
            for i,phase in enumerate(phases):
                plus[i+1] = phase*(plus[i]+radiated[i])
            for i in reversed(range(len(phases))):
                minus[i] = phases[i]*(minus[i+1]+radiated[i+1])
            return np.fft.ifft2(plus),np.fft.ifft2(minus)

        def emit(e):
            return -.5*response(admittance*e,True)

        left,right = np.fft.fft2(f),np.fft.fft2(b)
        drive = sum(incoming(left,right,np.zeros(shape,complex))).ravel()

        def apply(flat):
            e = flat.reshape(shape)
            radiation = emit(e)
            return (e-np.fft.ifft2(radiation)-sum(incoming(0,0,radiation))).ravel()

    op = LinearOperator((drive.size,drive.size),matvec=apply,dtype=complex)
    solution,info = gmres(op,drive,rtol=0,atol=tolerance_V_m,maxiter=max_iterations,
                          callback=lambda _: None,callback_type="legacy")
    residual = float(np.linalg.norm(apply(solution)-drive))
    if media_n is None:
        fields = solution.reshape(shape)
        fronts,backs = incoming(left,right,emit(fields))
    else:
        fields,fronts,backs = unpack_waves(solution,f,b)

    def report(sheet,frame,e,j,f,b,index):
        fraction = sheet["heat_fraction"]
        area = dx*dy*1e-18
        def work(current):
            return .5*area*np.sum((e*current.conj()).real,axis=0)

        absorbed = work(j)
        # Forward = e-b, reverse = e-f. Include incident/outgoing cross terms.
        if media_n is None:
            flux = work(np.fft.ifft2(response(2*(f+b-e),False)))
            metadata = dict(evanescent_bins=int(np.count_nonzero(q.imag)))
        else:
            h1,h2 = axial[index:index+2]
            flux = work((magnetic(2*f-e,h1)+magnetic(2*b-e,h2))/vacuum_z)
            metadata = dict(media_n=list(media_n[index:index+2]),
                            evanescent_bins_by_side=[int(np.count_nonzero(h.imag)) for h in (h1,h2)])
        heat = None
        if info==0 and residual<=tolerance_V_m:
            points = [[(o+i*dx*a+l*dy*c)*1e-9 for o,a,c in zip(frame["origin_nm"],u,v)]
                      for l in range(ny) for i in range(nx)]
            edges = [[x*d*1e-9 for x in axis] for axis,d in ((u,dx),(v,dy))]
            watts = (fraction*absorbed).ravel().tolist()
            heat = dict(source=sheet["source"],frame="bench",points_m=points,cell_edges_m=edges,
                        power_W=watts,total_W=fsum(watts))

        def pairs(a):
            return np.stack((a.real,a.imag),axis=-1).tolist()

        return dict(status="converged" if heat is not None else "unresolved",sheet=sheet,frame=frame,
                    residual_V_m=residual,**metadata,
                    surface_E_V_m=pairs(e),current_A_m=pairs(j),forward_V_m=pairs(e-b),
                    reverse_V_m=pairs(e-f),absorbed_W=float(absorbed.sum()),
                    nonthermal_W=float((1-fraction)*absorbed.sum()),pixel_absorbed_W=absorbed.tolist(),
                    flux_drop_W=float(flux.sum()),pixel_flux_drop_W=flux.tolist(),heat=heat)

    layers = []
    for index,(sheet,y,e,f,b) in enumerate(zip(sheets,ys,fields,fronts,backs)):
        origin = [o+fsum(gaps_nm[:index])*a for o,a in zip(frame["origin_nm"],normal)]
        layers.append(report(sheet,dict(frame,origin_nm=origin),e,y*e,f,b,index))
    return dict(status=layers[0]["status"],layers=layers,residual_V_m=residual,
                absorbed_W=fsum(item["absorbed_W"] for item in layers),
                flux_drop_W=fsum(item["flux_drop_W"] for item in layers))


def windows(*, front, frame, sheets, padding, tolerance_W, back=None, **settings):
    """Compare two zero-extended finite arrays with fixed physical sample spacing."""
    import numpy as np
    from .aperture_path import _basis
    low,high = padding
    if (any(type(n)!=int for n in padding) or not 0<=low<high
            or not _number(tolerance_W) or tolerance_W<0):
        raise ValueError("use two increasing nonnegative padding counts and a watt tolerance")
    u,v,_ = _basis(frame)
    ny,nx,_ = np.shape(front["ex"])

    def solve_window(n):
        def extend(data,scalar=False):
            a = np.asarray(data)
            if scalar and a.shape==(2,):
                a = np.broadcast_to(a,(ny,nx,2))
            if a.shape!=(ny,nx,2):
                raise ValueError("expected aligned complex samples")
            return np.pad(a,((n,n),(n,n),(0,0))).tolist()

        def pad_field(p):
            return None if p is None else dict(p,ex=extend(p["ex"]),ey=extend(p["ey"]))

        origin = [o-n*(front["dx_nm"]*a+front["dy_nm"]*b)
                  for o,a,b in zip(frame["origin_nm"],u,v)]
        layers = [dict(row,admittance_S=extend(row["admittance_S"],True)) for row in sheets]
        return stack(front=pad_field(front),back=pad_field(back),sheets=layers,
                     frame=dict(frame,origin_nm=origin),**settings)

    coarse = solve_window(low)
    if coarse["status"]=="missing_dependency":
        return coarse
    fine = solve_window(high)
    def crops(result,n):
        return np.asarray([r["pixel_absorbed_W"] for r in result["layers"]])[:,n:n+ny,n:n+nx]
    changes = np.abs(crops(fine,high)-crops(coarse,low)).sum(axis=(1,2))
    ok = coarse["status"]==fine["status"]=="converged" and changes.sum()<=tolerance_W
    result = dict(status="within_tolerance" if ok else "unresolved",padding=padding,
                  coarse_W=coarse["absorbed_W"],coarse_residual_V_m=coarse["residual_V_m"],
                  coarse_status=coarse["status"],fine=fine,layer_l1_W=changes.tolist(),
                  total_l1_W=float(changes.sum()),tolerance_W=tolerance_W)
    if not ok:
        for layer in fine["layers"]:
            layer["heat"] = None
    return result


if __name__=="__main__":
    import json
    import sys
    json.dump(stack(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
