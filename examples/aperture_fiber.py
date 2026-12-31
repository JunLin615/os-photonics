"""Synthetic finite aperture, open-fiber projection and independent port replay."""
from math import isclose
from os_photonics import fiber_trace, port_receiver, touchstone


def request(shift_nm=0):
    return dict(source="synthetic square, prescribed trace at fiber", frequency_Hz="193e12",
                start_nm=2500, reference_ohm=50, right="dark",
                parameters=dict(length_nm=10000, modes=["HE11_x","HE11_y","TE01","TM01"],
                                radius_nm=500, n_core=1.8, n_clad=1, alpha_power_m_inv=100),
                left=dict(axis_nm=[shift_nm,0], aperture=dict(
                    source="synthetic x polarization", origin_nm=[0,0], target_origin_nm=[-3000,-3000],
                    plane=dict(ex=[[[1,0]]], ey=[[[0,0]]], field_unit_v_m=1e6, dx_nm=1200, dy_nm=1200),
                    gap_nm=2500, subcells=6, dx_nm=150, dy_nm=150, shape=[41,41])))


if __name__ == "__main__":
    for offset in (0, 450):
        args = request(offset)
        result = fiber_trace.solve(**args)
        projection, report = result["projections"]["left"], result["report"]
        component = touchstone.export_snp(report)
        reread = touchstone.read_snp(**component)["samples"][0]
        assert reread["S"] == report["samples"][0]["S"]
        received = port_receiver.solve(report=report, source=args["source"], lines=[result["line"]],
                                       power_unit="W", phase="exp(-iwt)", channels=component["channels"],
                                       reference_planes_nm=component["reference_planes_nm"])
        assert received == result["receiver"]
        flux = sum(map(sum, result["aperture"]["flux_z_W_m2"]))*150**2*1e-18
        assert isclose(flux, projection["input_net_W"], rel_tol=1e-12)
        print(offset, flux, projection["forward_W"], received["output_power"][4:])
