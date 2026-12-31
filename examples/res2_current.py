"""CC BY 4.0, T. J. Antosiewicz, Zenodo 6205431. See docs/res2.md."""
from pathlib import Path
from os_photonics.mueller_scan import solve

scans = [dict(angle_deg=t,kind="measured",permission="CC BY 4.0",
              source="Tomasz J. Antosiewicz, Zenodo 6205431, ReS2 1-s5-o1, selected and reformatted",
              text=Path(__file__).with_name(name).read_bytes().decode())
         for t,name in [(30,"res2_s5.txt"),(45,"res2_s5_45.txt")]]
for scale in (None,.3):
    lobes = [dict(angle_deg=t,wavelength_nm=w,weight=.1,M11=scale,radius=.003)
             for t in (30,45) for w in range(600,605)]
    beam = dict(id="p",stokes_quv=[1,0,0],weight_tv=.01,wing=.002,
                incident_W=.001,responsivity_A_W=[.5,.5],lobes=lobes)
    args = dict(scans=scans,bins=[beam],receiver_source="synthetic 1 mW p and 0.5 A/W",
                calibration_source="hypothetical error, wing and absolute return",limits_A=[.000115,.000125])
    out = solve(**args)
    print(scale,out["status"],out["current_A"],out["rows"]["p"]["uncovered_W_upper"])
    states = {s["status"] for s in out["rows"]["p"]["samples"]}
    if scale is None:
        assert states=={"missing_absolute"} and out["current_A"]==[0.,.0005]
    else:
        assert states=={"bounded"}
        # For p only, the measured first row suffices for all-polarization return.
        m12 = [float(row.split()[1]) for scan in scans for row in scan["text"].splitlines()[1:]]
        direct = .0005*scale*(1+sum(m12)/len(m12))
        assert out["current_A"][0]<=direct<=out["current_A"][1]
        print("nominal A",direct)
