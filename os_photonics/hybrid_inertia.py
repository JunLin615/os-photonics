"""Lumped axial dynamics of sliding guide blocks and native wave transport."""
from copy import deepcopy
import math

from . import hybrid_impact as imp
from .hybrid_facet import np
from .hybrid_slide import reaction, Unresolved


def advance(*,mass_kg,stiffness_N_m,damping_Ns_m,x_m,velocity_m_s,force_N,
            duration_s,free_gap_m,compliance_m_N,gap_slopes,loss_s_m,tolerance_m,_shear=None):
    """Midpoint chain with an energy discrete gradient on the P1 contact dual."""
    from scipy.optimize import root
    m,K,D,x,v,F,g,C,A = (np.asarray(a,float) for a in (mass_kg,stiffness_N_m,
        damping_Ns_m,x_m,velocity_m_s,force_N,free_gap_m,compliance_m_N,gap_slopes))
    h = duration_s
    n = len(m)
    C = C.reshape(len(g),len(g))
    A = A.reshape(len(g),n)
    if (not n or not 0<h<math.inf or not 0<=loss_s_m<math.inf or not 0<=tolerance_m<math.inf
            or any(a.shape!=(n,) for a in (m,x,v,F)) or g.ndim!=1 or min(m)<=0
            or any(not np.isfinite(a).all() for a in (m,K,D,x,v,F,g,C,A))
            or K.shape!=(n,n) or D.shape!=(n,n)):
        raise ValueError("positive masses and duration, finite block matrices and loads")
    for M in (K,D,C):
        if M.size and (np.max(abs(M-M.T))>1e-9*np.max(abs(M))
                       or np.linalg.eigvalsh(M)[0]<-1e-10*np.max(abs(M))):
            raise ValueError("symmetric PSD stiffness, damping and compliance")
    start = reaction(C,g,tolerance_m)
    def law(u):
        dz = h*(A@u)
        end = reaction(C,g+dz,tolerance_m)
        mean = (start+4*reaction(C,g+.5*dz,tolerance_m)+end)/6
        change = float((end-start)@C@(end+start))/2
        # Correct only the work component, retaining physical Simpson loads
        # for friction and compression-only dissipation.
        correction = np.zeros_like(dz)
        if dz.size and max(abs(dz))>1e-12*max(abs(g)):
            correction = dz*((change+mean@dz)/(dz@dz))
        drag = loss_s_m*mean*np.maximum(0.,-dz/h)
        force = A.T@(mean-correction+drag)
        if _shear:
            force += _shear(mean,u,h)[0]
        return force,mean,end,-drag*dz,change
    B = np.diag(2*m/h)+D+h*K/2
    rhs = F-K@x+2*m*v/h
    def residual(u):
        return B@u-rhs-law(u)[0]
    u = root(residual,np.linalg.solve(B,rhs),tol=1e-11).x
    load,mean,end,loss,change = law(u)
    if not np.isfinite(u).all() or max(abs(residual(u)))>1e-9*max(
            max(abs(B)@abs(u)),max(abs(rhs)),max(abs(load))):
        raise Unresolved("distributed contact momentum")
    dx = h*u
    w = 2*u-v
    kinetic = float((m*(w-v))@u)
    spring = float(dx@K@(x+dx/2))
    damping = float(dx@D@u)
    drive = float(dx@F)
    sliding = {}
    friction = 0.
    if _shear:
        traction,losses = _shear(mean,u,h)
        friction = sum(losses)
        sliding = dict(friction_J=friction,stop_loss_J=losses,shear_N=traction.tolist())
    return dict(**sliding,x_m=(x+dx).tolist(),velocity_m_s=w.tolist(),dx_m=dx.tolist(),
                force_N=F.tolist(),contact_N=load.tolist(),kinetic_change_J=kinetic,
                spring_change_J=spring,drive_work_J=drive,damper_J=damping,
                contact_change_J=change,start_J=float(start@C@start)/2,
                mean_N=mean.tolist(),compression_N=end.tolist(),node_loss_J=loss.tolist(),
                impact_J=float(sum(loss)),balance_J=float(drive-kinetic-spring-damping-change-sum(loss)-friction))


def _pairs(a):
    return np.stack([a.real,a.imag],axis=-1).tolist()


def follow(*,before_H,after_H,min_cosine):
    """Rectangular polar transport on two sets of native H traces (real/imag pairs)."""
    def frame(values):
        a = np.asarray(values,float)
        if a.ndim!=3 or a.shape[-1]!=2 or not np.isfinite(a).all():
            raise ValueError("one complex trace per row")
        M = (a@[1,1j]).T
        if not len(values) or np.linalg.matrix_rank(M)!=len(values):
            raise ValueError("require independent modal traces")
        u,_,v = np.linalg.svd(M,full_matrices=False)
        return u@v
    if not 0<min_cosine<=1:
        raise ValueError("positive principal cosine threshold up to unity")
    a,b = frame(before_H),frame(after_H)
    u,s,v = np.linalg.svd(b.conj().T@a,full_matrices=False)
    keep = s>=min_cosine
    R = u[:,keep]@v[keep]
    rank = int(sum(keep))
    return dict(cosines=s.tolist(),after_from_before=_pairs(R),rank=rank,
                unmatched_before=a.shape[1]-rank,unmatched_after=b.shape[1]-rank)


def _track(step,previous,threshold):
    lines = {v["frequency_Hz"]:v.get("native_incident",d["incident"])
             for v,d in zip(step["receiver"]["lines"],step["drive"]["lines"])}
    now = {}
    records = []
    for row in step["returned"]["report"]["samples"]:
        hz = row["frequency_Hz"]
        if hz not in lines or row["status"]!="solved":
            continue
        H = np.array(row["native_H"])
        incident = np.asarray(lines[hz])@[1,1j]
        retained = (np.asarray(row["S"])@[1,1j])@incident
        out = np.array(row["local_from_reference"])@retained
        for other in row["other_guided"]:
            out[other["native_index"]] = (np.asarray(other["S"])@[1,1j])@incident
        for side in ("left","right"):
            mask = [p["side"]==side for p in row["native_ports"]]
            trace,wave = H[mask],out[mask]
            key = hz,side
            item = dict(side=side,frequency_Hz=hz,outgoing_sqrt_W=_pairs(wave))
            if key in previous:
                old,signal = previous[key]
                link = follow(before_H=old,after_H=trace,min_cosine=threshold)
                R = np.asarray(link["after_from_before"])@[1,1j]
                pred = R@signal
                overlap = np.vdot(pred,wave)
                item.update(link=link,previous_in_current_sqrt_W=_pairs(pred),
                    unmatched_previous_W=float(np.linalg.norm(signal-R.conj().T@pred)**2),
                    correlation_W=_pairs(overlap),phase_rad=float(np.angle(overlap)) if overlap else None)
            now[key] = trace,wave
            records.append(item)
    step["wave_history"] = records
    return now


def _reload(refined,offsets,z,T,moved,predicted,tolerance):
    """Split remeshing work at old T from reversible thermal contact work."""
    from .hybrid_contact import contact
    settings = refined["settings"]
    grid = settings["target"]
    mount = settings["lead_mechanics"]["shared"]
    solid = deepcopy(mount["solid"])
    band = refined["band"]
    start,end = band["exterior_planes_nm"]
    layers = band["parameters"]["layers"]
    stack = [dict(length_nm=-start),*layers,
             dict(length_nm=end-math.fsum(v["length_nm"] for v in layers))]
    ids = {}
    block = 0
    for group in mount["groups"]:
        if group is None:
            block += 1
            continue
        for j in group:
            for index in solid["tetrahedra"][j]:
                ids[index] = block
    for j,index in ids.items():
        node = solid["nodes_m"][j]
        node[:2] = (node[:2]+1e-9*offsets[index]).tolist()
    def potential(temp):
        result = contact(grid,temp,solid,mount["stress_free_K"],mount["tolerance_m"],
                         stack,mount["groups"],start,mount["stops"],True,z)[-1]
        load = np.asarray([v["compression_N"] for s in result["stops"] for v in s["nodes"]])
        C = np.asarray(result["compliance_m_N"]).reshape(len(load),len(load))
        return float(load@C@load)/2
    baseline = potential(T)
    # The two planes adjoining each contact share a common temperature
    # correction, i.e. exchange energy in proportion to local capacity.
    nx,ny,nz = grid["shape"]
    mask = np.zeros((nz,ny,nx))
    for s in mount["stops"]:
        mask[s["face"]-1:s["face"]+1] = 1.
    mask = mask.ravel()
    C = mask@np.array(moved["capacity_J_K"])
    if not 0<C<math.inf:
        raise ValueError("require positive finite capacity across contact planes")
    Q = 0.
    for i in range(10):
        corrected = np.array(moved["temperature_K"])+mask*(Q/C)
        if min(corrected)<=0:
            raise Unresolved("nonpositive contact temperature")
        final = potential(corrected.tolist())
        residual = final-baseline+Q
        if abs(residual)<=tolerance:
            return dict(geometry_work_J=baseline-predicted,thermal_contact_change_J=final-baseline,
                        exchange_J=float(Q),residual_J=residual,iterations=i+1,
                        contact_potential_J=final,temperature_K=corrected.tolist())
        Q = baseline-final
    raise Unresolved("contact heat iteration")


def _ledger(step,normal,tangent,thermal,moved,reload,reciprocal,thermal_drive,missing,h):
    pair = normal,tangent
    work = sum(v["drive_work_J"] for v in pair)-thermal_drive+reload["geometry_work_J"]
    mechanical = sum(v["kinetic_change_J"]+v["spring_change_J"] for v in pair)
    mechanical += tangent["contact_change_J"]+reload["contact_potential_J"]-normal["start_J"]
    # For a temperature-dependent force b(T-T0), U contains b T0 x.
    reference = -thermal_drive-float(sum(reciprocal))
    leak = missing+sum(a["damper_J"] for a in pair)
    energy = thermal["intervals"][0]
    bath = energy["environment_J"]+energy["sink_J"]
    deposit = sum(step["mapping"]["covered_heat_W"])*h
    flow = moved["inlet_J"]-moved["unmapped_J"]
    stored = float(np.dot(moved["capacity_J_K"],reload["temperature_K"])-
                   np.dot(step["capacity_J_K"],step["temperature_K"]))
    return dict(external_work_J=work,mechanical_change_J=mechanical,reference_change_J=reference,
                thermal_drive_J=thermal_drive,reciprocal_cell_J=reciprocal.tolist(),
                export_J=leak,bath_J=bath,optical_deposit_J=deposit,flow_J=flow,
                thermal_change_J=stored,balance_J=float(
                    work+deposit+flow-mechanical-reference-stored-bath-leak))


def solve(*,axial,contact_tolerance_J,min_cosine,**case):
    """Recompute the native optical response and moving solid at every accepted step."""
    if not 0<contact_tolerance_J<math.inf or not 0<min_cosine<=1:
        raise ValueError("positive contact tolerance and cosine in (0,1]")
    return imp.solve(normal_mount=axial,_distributed=(contact_tolerance_J,min_cosine),**case)


def example():
    case = imp.example()
    case.pop("normal_mount")
    case.update(physics_source="OS Physics e9cf20f7f88c7a686d5ab54d9f195a32586a1c78",
        contact_tolerance_J=1e-25,min_cosine=.95,
        axial=dict(mass_kg=[1e-15,2e-15,1.2e-15],x_m=[0.,-.12e-9,0.],
                   velocity_m_s=[0.,.45,0.],loss_s_m=.7,cells=[1,16,42],
                   force_N_K=[1e-9,-2e-9,1e-9],neutral_K=300.,
                   stiffness_N_m=[[60,-20,0],[-20,50,-20],[0,-20,60]],
                   damping_Ns_m=(np.eye(3)*1e-8).tolist()))
    for item in case["intervals"]:
        item["normal_N"] = [0.,0.,0.]
    return case


if __name__=="__main__":
    import json
    import sys
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
