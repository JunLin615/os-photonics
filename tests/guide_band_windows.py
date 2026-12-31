"""Synthetic tilted observations across cutoff and finite absorbing leads."""
import json
import numpy as np
from os_photonics import hybrid_band, hybrid_facet, port_receiver
from os_photonics.utilities import guide

p = guide("hybrid_facet")["example"]
p.pop("wavelength_nm")
p["right"] = p["left"]
p["layers"] = [dict(guide=dict(p["left"],core_nm=[390,210]),length_nm=400,shape=[2,2,2],k_core=.01)]
planes = [-370,1090]
freq = ["280e12","250e12"]
windows = [dict(id=s,side=s,center_nm=[70,-40],width_nm=[300,200],angle_rad=.3,distance_nm=50)
           for s in ("left","right")]
args = dict(parameters=p,frequencies_Hz=freq,min_overlap=.9,source="synthetic",save_traces=True,
            exterior_planes_nm=planes,windows=windows,
            project_waves=dict(left=[[[.96,0],[0,.28]]],right=[[[0,.96],[.28,0]]]))
channels = ["left0","right0"]
gauge = [[[0,1],[0,0]],[[0,0],[1,0]]]
request = dict(source="synthetic",channels=channels,reference_planes_nm=planes,
               phase="exp(-iwt)",power_unit="W",
               gauges=[dict(incident=gauge,outgoing=gauge,common_channels=channels,native_channels=channels,
                            frequency_Hz=f,source="synthetic") for f in freq],
               lines=[dict(frequency_Hz=f,incident=[[.01,0],[.003,0]]) for f in freq])
for loss in (0,.012):
    report = json.loads(json.dumps(hybrid_band.solve(**args,exterior_leads=dict(right=dict(k_core=loss)))))
    assert report["status"]=="solved"
    result = port_receiver.solve(report=report,**request)
    for row,record in zip(report["samples"],result["lines"]):
        # Replace the bare input phase with a real section, including the
        # full evanescent field. Read both planes in the unreduced basis.
        layers = [dict(guide=p["left"],length_nm=370),*p["layers"],
                  dict(guide=p["right"],length_nm=690,k_core=loss)]
        facet = hybrid_facet.solve(**dict(p,layers=layers),windows=windows,wavelength_nm=row["wavelength_nm"])
        matrix = np.array([[complex(*z) for z in r] for r in row["local_from_reference"]])
        a = matrix @ [.01j,.003]
        native = hybrid_facet.drive(facet["fine"],np.column_stack((a.real,a.imag)).tolist())
        for key,values in native["windows_W"].items():
            for name,value in values.items():
                np.testing.assert_allclose(record["windows_W"][key][name],value,atol=2e-16)
    for side,forms in result["windows_W"].items():
        for name,value in forms.items():
            assert value==sum(r["windows_W"][side][name] for r in result["lines"])
    print(loss,result["windows_W"])
    extra = dict(frequency_Hz="240e12",incident=[[1,0],[0,0]])
    partial = port_receiver.solve(report=report,**dict(request,lines=request["lines"]+[extra]))
    assert partial["windows_W"] is None and partial["covered_windows_W"]==result["windows_W"]
