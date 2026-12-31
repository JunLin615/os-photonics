"""Exact continuation across pulse, thermal endpoints, pole and boundary memory."""
from io import BytesIO
from os_photonics.yee3d import advance,solve

request = dict(source="synthetic",shape=[6,5,4],pitch_nm=50,courant=.49,steps=36,
               drives=[dict(ijk=[2,3,2],axis="z",J_A_m2=[1e13,-1e13]+[0]*34)],
               cells=[dict(ijk=[2,2,2],epsilon_r=2,sigma_S_m=3000,lorentz=[
                   dict(omega_rad_s=2e15,gamma_s_inv=4e13,delta_epsilon=.7)])],
               probes=[dict(ijk=[2,3,2],axis="x")],save_fields=True,
               heat=dict(origin_m=[0]*3,end_steps=[3,12,30,36],fractions=[.7]),
               absorber=dict(layers=4,strength=11))

def verify(case):
    state = None
    for k in (1,12,25):
        out = BytesIO()
        record = advance(case,resume=state,stop_step=k,output=out)
        assert record["completed_steps"]==k
        out.seek(0)
        state = out
    expected = solve(**case)
    assert advance(case,resume=state)==expected
    print(expected["work_J"],expected.get("absorber_J"),len(state.getvalue()))
    state.seek(0)
    try:
        advance(dict(case,courant=.51),resume=state)
    except ValueError as exc:
        assert "mismatch" in str(exc)
    else:
        raise AssertionError("different discretization accepted")

if __name__=="__main__":
    verify(request)
    verify(dict(request,heat=None,probes=[],cells=[],absorber=None))
    import numpy as np
    case = dict(request,drives=request["drives"]+[
        dict(ijk=[4,2,1],axis="x",J_A_m2=[2e13]*36),
        dict(ijk=[1,1,1],axis="y",J_A_m2=[-1e13]*36)])
    expected = solve(**case)
    for width in (1,4,19):
        tiled = dict(case,block_x=width)
        actual = solve(**tiled)
        for key in ("E_V_m","H_A_m","heat","probes","cells","work_J"):
            assert actual[key]==expected[key]
        np.testing.assert_allclose(actual["absorber_J"],expected["absorber_J"],rtol=2e-14)
        if width==4:
            verify(tiled)
    for boundary in (None,request["absorber"],dict(request["absorber"],method="pml")):
        tiled = dict(case,block_x=3,absorber=boundary)
        disk = dict(tiled,disk=True)
        assert solve(**disk)==solve(**tiled)
        verify(disk)
