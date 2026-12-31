"""Sourced line-by-line pupil registration, sparse receivers and reference drift."""
from os_photonics import solve
from os_photonics.cubepolar import build, read_focus

case = dict(task="array_patch",source="synthetic",periods=[1,1],indices=[[[1.4,.04]]],pixel_nm=30,
            support=dict(n=1.5,gap_nm=0,feedback_rtol=1e-11))
pupil = dict(source="synthetic",power_W=.001,na=1.4,inner_na=.8,origin_xy_nm=[9,15])
receive = dict(source="synthetic",reference_sqrt_W=[1e-4,2e-5],phase_rad=[0,1])
lower = dict(na=1.4,inner_na=.8,analyzer=[1,0,0],receive=receive)
upper = dict(na=.95,side="upper",analyzer=[0,1,0],receive=receive)
moved = dict(lower,na=1.35,receive=dict(receive,origin_xy_nm=[15,0],reference_sqrt_W=[0,3e-5]))
lines = [dict(wavelength_nm=532,glass_pupil=pupil,objectives=[lower,upper]),
         dict(wavelength_nm=550,glass_pupil=dict(pupil,power_W=.002,origin_xy_nm=[20,3]),objectives=[moved,None])]
packet = build(case,focus_lines=lines)
assert packet["channel_wavelengths_nm"]==[[532,550],[532]],packet
exposures = [dict(weight=.5,wavelength_nm=w,ensemble=[[1,[1,0],[0,0]]]) for w in [532,550]]
r = read_focus(packet,exposures)
assert r["status"]=="partial" and r["device"]["status"]=="computed"
assert r["channels"][0]["covered_input_W"]==.0015
assert r["channels"][1]["missing_input_W"]==.001
direct = solve(dict(case,wavelength_nm=550,operation="finite",
                    support=dict(case["support"],glass_pupil=lines[1]["glass_pupil"],collection=moved)))["result"]
frame = direct["finite"]["beam"]["receive"]["frames"][1]
assert abs(frame["balanced_W"]-r["rows"][1]["channels"][0]["frames"][1]["balanced_W"])<1e-16
missing = read_focus(packet,[dict(exposures[0],wavelength_nm=561,weight=1,power_W=.003)])
assert missing["flux"]["missing_input_W"]==.003

# Distinct schedules preserve repeated phases and never mix by ordinal alone.
from os_photonics.cubepolar import check_focus
changed=dict(moved,receive=dict(moved["receive"],phase_rad=[0,.5,.5]))
varied=build(case,focus_lines=[lines[0],dict(lines[1],objectives=[changed,None])])
new=read_focus(varied,exposures)
groups=new["channels"][0]["covered_contribution"]["frame_groups"]
assert [g["weight"] for g in groups]==[.5,.5]
assert [[f["phase_rad"] for f in g["frames"]] for g in groups]==[[0,1],[0,.5,.5]]
program=dict(source="synthetic",steps_rad=[[0,1],None])
shots=[exposures[0],dict(exposures[1],phase_program=program)]
rephased=read_focus(varied,shots)
assert rephased["channels"]==r["channels"]
assert rephased["flux"]==r["flux"]
# Check both ports against a direct, separately driven synthetic exposure.
direct_frames=direct["finite"]["beam"]["receive"]["frames"]
holdout=dict(source="direct",kind="synthetic",rows=[
    dict(exposure="line",wavelength_nm=550,channel=0,step=i,phase_rad=f["phase_rad"],
         **{k:[f[k]-1e-16,f[k]+1e-16] for k in ("plus_W","minus_W")})
    for i,f in enumerate(direct_frames)])
report=check_focus(varied,dict(line={k:v for k,v in shots[1].items() if k!="weight"}),holdout)
assert [c["status"] for c in report["checks"]]==["consistent","consistent","unavailable"]
