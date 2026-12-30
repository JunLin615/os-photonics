"""Synthetic rigid optical bench with two prescribed ideal mirror loads."""
from math import atan2, cos, dist, fsum, hypot, isclose, sin

from os_physics import solve

C = 299792458.
POWER_W = 1.
ARM_M = .010
SPRING_NM_RAD = .01
LIMIT_RAD = 20e-9
SOURCE = "synthetic independent normal-incidence vacuum mirrors, perfect reflection"


def prescribed(sign):
    # Double-sided patches. The beam hits the face opposing propagation.
    if sign not in (-1,1):
        raise ValueError("use either couple orientation")
    nodes,faces,points,normals,loads = [],[],[],[],[]
    for side in (1,-1):
        x = side*ARM_M
        for face in (-1,1):
            i = len(nodes)
            nodes.extend([[x+u*.001,face*.001,v*.001] for u,v in [(-1,-1),(1,-1),(0,2)]])
            faces.append([i,i+1,i+2] if face<0 else [i,i+2,i+1])
        direction = sign*side
        points.append([x,-direction*.001,0.])
        normals.append([0.,-direction,0.])
        loads.append([0.,direction*2*POWER_W/C,0.])
    return dict(kind="transfer",operation="force",frame="bench",mesh_frame="bench",
                source=SOURCE,nodes_m=nodes,triangles=faces,points_m=points,
                target_normals=normals,max_angle_deg=.1,tolerance_m=1e-10,forces_N=loads)


def moment(points,forces,origin):
    if len(points)!=len(forces):
        raise ValueError("one force per point required")
    pairs = list(zip(points,forces))
    return [fsum((x[j]-origin[j])*f[k]-(x[k]-origin[k])*f[j] for x,f in pairs)
            for j,k in [(1,2),(2,0),(0,1)]]


def bench(case,transfer):
    # Check before reducing a 3D load field to one rigid planar wrench.
    if (transfer["uncovered_indices"] or transfer["normal_rejected_indices"]
            or transfer["multiple_indices"] or transfer["covered_indices"]!=[0,1]
            or transfer["unmapped_norm_sum_N"]!=0 or hypot(*transfer["unmapped_N"])!=0):
        raise ValueError("incomplete or ambiguous mirror coverage")
    origin = [0.,0.,0.]
    loads = transfer["loads_N"]
    force = [fsum(col) for col in zip(*loads)]
    torque = moment(case["nodes_m"],loads,origin)
    expected = moment(case["points_m"],case["forces_N"],origin)
    if (hypot(*force)>1e-20 or dist(force,transfer["mapped_N"])>1e-20
            or hypot(*transfer["balance_error_N"])>1e-20
            or hypot(*torque[:2])>1e-22 or dist(torque,expected)>1e-22
            or dist(torque,transfer["mapped_moment_Nm"])>1e-22
            or hypot(*transfer["covered_moment_error_Nm"])>1e-22):
        raise ValueError("inconsistent planar wrench")
    # A free unloaded arm follows the pivot. Only the ground spring
    # resists its rigid rotation. No member stiffness is used as a proxy.
    pivot = dict(point_m=[0.,0.],tolerance_m=1e-12,fixed_axes=[0,1],
                 spring=[0.,0.,SPRING_NM_RAD])
    member = dict(nodes=[0,1],E_Pa=1e9,area_m2=1e-6,I_m4=1e-13,rho_kg_m3=1000.)
    state = solve(dict(kind="frame",nodes_m=[[0.,0.],[.01,0.]],elements=[member],
                       loads=[[force[0],force[1],torque[2]],[0.,0.,0.]],
                       anchors={"pivot":pivot},metadata=dict(source=SOURCE)))
    theta = state["displacement_m_rad"][0][2]
    reaction = state["spring_N_Nm"][0][2]
    # Reflect an independent incoming ray (-1,0) about the rotated normal.
    nx,ny = cos(theta),sin(theta)
    angle = atan2(2*nx*ny,-1+2*nx*nx)
    if (hypot(*state["reaction_N_Nm"][0][:2])>1e-19 or
            abs(reaction+torque[2])>1e-20 or
            abs(state["displacement_m_rad"][1][2]-theta)>1e-17):
        raise ValueError("unbalanced rotational support")
    return dict(origin_m=origin,net_N=force,moment_Nm=torque,reaction_Nm=reaction,
                rotation_rad=theta,monitor_rad=angle,within_limit=abs(angle)<=LIMIT_RAD,
                absorbed_W=0.,covered=transfer["covered_indices"])


if __name__=="__main__":
    for sign in (1,-1):
        case = prescribed(sign)
        result = bench(case,solve(case))
        expected = sign*4*ARM_M*POWER_W/C
        assert isclose(result["moment_Nm"][2],expected,rel_tol=1e-12)
        assert isclose(result["rotation_rad"],expected/SPRING_NM_RAD,rel_tol=1e-10)
        assert isclose(result["monitor_rad"],2*expected/SPRING_NM_RAD,rel_tol=1e-10)
        assert not result["within_limit"]
        shifted = moment(case["points_m"],case["forces_N"],[.05,-.01,.03])
        assert dist(shifted,result["moment_Nm"])<1e-22
        print("Mirror couple",sign,result)
    for mode in ("off_surface","normal"):
        wrong = dict(case)
        if mode=="normal":
            wrong["target_normals"] = [[-v for v in n] for n in case["target_normals"]]
        else:
            wrong["points_m"] = [[x,y+.0001,z] for x,y,z in case["points_m"]]
        failed = solve(wrong)
        assert failed["uncovered_indices"]==[0,1] and hypot(*failed["unmapped_N"])==0
        assert isclose(failed["unmapped_norm_sum_N"],4*POWER_W/C,rel_tol=1e-12)
        if mode=="normal":
            assert failed["normal_rejected_indices"]==[0,1]
        try:
            bench(wrong,failed)
        except ValueError as exc:
            assert "coverage" in str(exc)
        else:
            raise AssertionError("accepted cancelling omissions")
        print("Rejected",mode,failed["unmapped_N"],failed["unmapped_norm_sum_N"])
