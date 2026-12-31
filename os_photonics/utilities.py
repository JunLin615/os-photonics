"""Runnable stdin examples for selected installed Python utilities."""
import json
from importlib import resources
from pathlib import Path


def _records():
    ideal = [[1,0,0],[0,1,0],[0,0,1]]
    def reading(incident,co,cross):
        return dict(incident_W=[incident]*2,co_W=[.9*incident*(co+.05*cross)]*2,
                    cross_W=[.9*incident*(cross+.05*co)]*2)
    def counts(split,t,c,**model):
        return dict(split=split,T=[t,t],C=[c,c],saturated=False,**model)
    def pilot(value):
        return dict(reading=[value,value],gain=[1,1],offset=[0,0])
    left,right = [dict(u=u,v=[-.04,.04]) for u in ([.62,.70],[.70,.78])]
    force = json.loads(resources.files("os_photonics").joinpath(
        "slit_force_example.json").read_text(encoding="utf8"))
    return {
        "workflow": ("solve","workflow",dict(steps=[
            dict(id="path",call="space_guide.frames",arguments=dict(
                points_nm=[[0,0,0],[0,0,200],[300,0,200]],up=[0,1,0])),
            dict(id="heat",call="space_guide.heat",arguments=dict(
                frames={"$result":["path"]},cells=[dict(segment=1,center_nm=[0,0,150],
                size_nm=[80,80,100],power_W=2e-6)]))],
            outputs={"$result":["heat"]})),
        "sheet_edges": ("solve","finite_aperture",dict(
            wavelength_nm=600,n=1,frame=dict(origin_nm=[0,0,0],u=[1,0,0],v=[0,1,0]),
            sheets=[dict(kind="synthetic",source="strip",pitch_nm=[120,120],
                         impedance_ohm=[[[200,20],[200,20]]],offset_nm=[0,0,z],
                         heat_fraction=.8) for z in (0,150)],
            waves=[dict(side="front",k_uv=[0,0],E_uv_V_m=[[1,0],[0,0]])],
            radial_nodes=24,azimuth_nodes=48,evanescent_limit=5)),
        "sheet_open": ("solve","finite_aperture",dict(
            source="synthetic patch",kind="synthetic",wavelength_nm=600,n=1,
            frame=dict(origin_nm=[0,0,0],u=[1,0,0],v=[0,1,0]),pitch_nm=[120,120],
            impedance_ohm=[[[200,20]]*2 for _ in range(2)],heat_fraction=.8,
            waves=[dict(side="front",k_uv=[0,0],E_uv_V_m=[[1,0],[0,0]])],
            radial_nodes=24,azimuth_nodes=48,evanescent_limit=5)),
        "sheet_heat": ("stack","finite_aperture",dict(
            front=dict(wavelength_nm=600,dx_nm=120,dy_nm=100,field_unit_v_m=1.,
                       ex=[[[1,0],[1,0],[1,0]]],ey=[[[0,0],[0,0],[0,0]]]),
            frame=dict(origin_nm=[0,0,0],u=[1,0,0],v=[0,1,0]),
            sheets=[dict(kind="synthetic",source="synthetic strip",wavelength_nm=600,
                         heat_fraction=.7,admittance_S=[[[0,0],[g,.001],[g,0]]])
                    for g in (.002,.004)],gaps_nm=[75],tolerance_V_m=1e-12,max_iterations=50)),
        "order_process": ("solve","order_bank",dict(
            model=dict(source="synthetic strip",solver="rcwa",harmonics=[4,6],tolerance=.01,
                       nodes=[dict(wavelength_nm=550,angle_deg=0,materials=dict(air=1,glass=1.5))]),
            designs=dict(strip=dict(period_nm=450,layers=[dict(thickness_nm=80,
                         segments=[[200,"air"],[250,"glass"]])])),
            scenarios=dict(nominal=[{}],biased=[dict(edges_nm=[-15])]),
            min_width_nm=190,min_depth_nm=70,requirements=[dict(lower_W=.0006,upper_W=.001,
                receiver=dict(axis=[0,0,1],half_angle_deg=5,lines=[dict(wavelength_nm=550,
                              angle_deg=0,power_W=.001,jones=[[0,0],[1,0]])]))])),
        "wedge_lot": ("solve", "wedge", _wedge_lot()),
        "wedge_system": ("solve", "wedge", dict(plate=_wedge(),coherence_range=[0,1],
            channels=[dict(id="pump",port="T",weights=[1,0],max_W=.00043),
                      dict(id="signal",port="T",weights=[0,1],min_W=.00043)])),
        "wedge": ("solve", "wedge", dict(_wedge(),coherence=[0,.5,1])),
        "process_film": ("solve","processcover",dict(
            device="film",source="synthetic coating",distance_nm=[47,183],
            stack=dict(substrate_n=1.5,layers=[dict(n=[2,.15],thickness_nm=44),
                dict(n=1.7,thickness_nm=100),dict(n=[1.4,.3],thickness_nm=50)]),
            samples=[dict(wavelength_nm=600,angle_deg=30,launch=dict(power_W=.001,
                jones=[[.5,0],[0,.5]],counter_jones=[[0,.5],[.5,0]],coherence=[.3,.4]))])),
        "process_lots": ("solve","processcover",_process_lots()),
        "plate_residual": ("solve","backside",dict(
            plate=dict(substrate_n=1.5,substrate_thickness_nm=12000,coherence=.8,
                       layers=[dict(material_id="film",thickness_nm=75)]),
            materials=[dict(source="synthetic "+str(n),indices=dict(film=n)) for n in (2,2.08)],
            metadata=dict(source="synthetic held plate",specimen="test",instrument="box",
                          wavelength_unit="nm",power_unit="percent",kind="synthetic"),
            holdout_csv="wavelength,angle_deg,polarization,R,abs_error_R\n600,30,unpolarized,21,1\n",
            width_nm=5,width_deg=2,grids=[[1,1],[4,4]])),
        "film_seed": ("solve","design",dict(source="synthetic high reflector",
            materials={k:dict(n=n,bounds_nm=[30,250]) for k,n in (("H",2.2),("L",1.4))},
            stack=dict(substrate_n=1.5),tick_nm=.1,
            recipes=[dict(id=str(i),wavelength_nm=600,angle_deg=0,
                          quarters=[["H",1],["L",1]]*i) for i in (3,6)],
            scenarios=[dict(id="thick",relative=.01)],
            targets=[dict(id="mirror",quantity="R",direction="max",limit=.98,
                          reduction="worst",weight=1,samples=[
                              dict(wavelength_nm=600,polarization=p,angle_deg=a,weight=1)
                              for a in (0,10) for p in ("s","p")])])),
        "optics_coating": ("solve", "optics_coating", dict(
            source="synthetic absorbing splitter", coating_id="FOLD", kind="BEAMSPLITTER",
            stack=dict(layers=[dict(n=[2,.02], thickness_nm=80)], substrate_n=1),
            wavelength_nm=[520,532,544], aoi_deg=[40,45,50], power_atol=.005)),
        "order_bank": ("solve", "order_bank", dict(source="synthetic L cell",solver="crossed",
            geometry=dict(period_nm=500,period_y_nm=435,layers=[dict(thickness_nm=80,
                indices=[["a","b","a"],["a","b","b"],["a","a","a"]])]),
            nodes=[dict(wavelength_nm=600,angle_deg=19,azimuth_deg=31,materials=dict(a=1,b=1.4))],
            harmonics=[1,2],tolerance=.04)),
        "open_heat": ("solve", "open3d", dict(source="synthetic finite support and detector",
            pitch_nm=40,ijk=[[0,0,0],[1,0,0],[0,0,2]],receiver_start=2,
            bath_K=300,bath_W_K=[0,2e-10,1e-10],links=[[0,1,1e-10]],valid_K=[295,330],
            tolerance_K=1e-6,lines=[dict(wavelength_nm=532,irradiance_W_m2=1e6,
                n=[[1.8,.02],[1.3,.07],[1.5,.15]],dn_dK=[[0,.001],-.001,[.002,.001]])])),
        "yee3d": ("solve","yee3d",dict(source="synthetic PEC pulse",shape=[10,9,8],
            pitch_nm=40,courant=.5,steps=40,
            cells=[dict(ijk=[5,4,4],epsilon_r=2.25,sigma_S_m=10000)],
            drives=[dict(axis="x",ijk=[2,4,4],J_A_m2=[0,1e6,2e6,0,-2e6,-1e6]+[0]*34)],
            probes=[dict(axis="x",ijk=[7,4,4])])),
        "open3d": ("solve", "open3d", dict(source="synthetic dielectric rod", wavelength_nm=532,
            pitch_nm=40, cells=[dict(ijk=[i,0,0], n=[1.8,.02]) for i in range(2)])),
        "rcwa": ("solve", "rcwa", dict(source="synthetic ternary cell", wavelength_nm=600,
            period_nm=900, angle_deg=12, polarization="p", harmonics=[5, 9], tolerance=.003,
            layers=[dict(thickness_nm=150, segments=[[150,1],[300,[1.4,.02]],[450,1.2]])],
            samples=[dict(layer=0, local_nm=75)])),
        "coating_record": ("solve", "coating_batch", _coating_record()),
        "coating_lot": ("solve", "coating_lot", _coating_lot()),
        "coating_manifest": ("solve", "coating_lot", _coating_manifest()),
        "finite_aperture": ("solve", "finite_aperture", dict(
            source="synthetic square aperture", origin_nm=[0,0], target_origin_nm=[-400,0],
            plane=dict(field=[[[1,0]]], dx_nm=500, dy_nm=500, wavelength_nm=500),
            shape=[1,3], dx_nm=400, dy_nm=400, gap_nm=1500, subcells=16)),
        "aperture_patches": ("solve", "aperture_return", _patches()),
        "aperture_return": ("solve", "aperture_return", _aperture_return()),
        "aperture_fringe": ("solve", "finite_aperture", _aperture_fringe()),
        "camera_readout": ("solve", "camera_readout", _camera_readout()),
        "aperture_camera": ("solve", "finite_aperture", _aperture_camera()),
        "aperture_tiles": ("solve", "finite_aperture", dict(path=_aperture(),first=[0,0],shape=[1,1])),
        "aperture_path": ("solve", "finite_aperture", _aperture()),
        "aperture_sampling": ("solve", "finite_aperture", dict(_aperture(), stop_index=0)),
        "field_coupler": ("solve", "field_relay", dict(
            source="synthetic phase-locked arms", wavelength_nm=500, shape=[1,2],
            target_origin_nm=[-50,0], dx_nm=100, dy_nm=200, steps=[dict(gap_nm=125)],
            arms=[dict(dx_nm=200, dy_nm=200, origin_nm=[0,0], phase_rad=0,
                       ex=[[[1,0]]], ey=[[[0,0]]], field_unit_v_m=2),
                  dict(dx_nm=100, dy_nm=200, origin_nm=[-50,0], phase_rad=0,
                       ex=[[[0,2]]*2], ey=[[[0,0]]*2], field_unit_v_m=1)])),
        "field_relay": ("solve", "field_relay", dict(
            plane=dict(wavelength_nm=500, dx_nm=300, dy_nm=200, field_unit_v_m=1,
                       ex=[[[1,0],[0,1],[-1,0],[0,-1]]], ey=[[[0,0]]*4]),
            origin_nm=[0,0], magnification=2, shape=[2,8], dx_nm=300, dy_nm=200,
            target_origin_nm=[-150,-100], steps=[dict(gap_nm=125)])),
        "field_csv": ("solve", "screens", dict(
            source="synthetic forward plane", kind="synthetic", phase="exp(+iwt)",
            shape=[1,1], dx_nm=200, dy_nm=200, steps=[dict(gap_nm=125)],
            text="wavelength_nm,x_nm,y_nm,z_nm,component,real,imag,unit\n"
                 "500,0,0,650,ex,0,-2,peak_V/m\n500,0,0,650,ey,0,0,peak_V/m\n")),
        "screen_power": ("solve", "screens", dict(
            source="synthetic incoherent orthogonal lines", dx_nm=200, dy_nm=200,
            modes=[dict(id="green", wavelength_nm=500, power_W=.001, ex=[[[1,0]]], ey=[[[0,0]]]),
                   dict(id="red", wavelength_nm=600, power_W=.002, ex=[[[0,0]]], ey=[[[0,2]]])],
            steps=[dict(gap_nm=125, save=True, detector=dict(
                       shape=[1,2], center_nm=[0,0], pitch_nm=[100,200])),
                   dict(gap_nm=150, jones=[[[[[1,0],[0,0]],[[0,0],[.5,0]]]]],
                        detector=dict(shape=[1,1], center_nm=[0,0], pitch_nm=[200,200]))])),
        "focus_feedback": ("run","focus_loss",dict(source="synthetic gated receiver",
            case=dict(source="synthetic immersed layer",wavelength_nm=532,rear_n=1.5,
                      jones=[[1,0],[0,0]],glass_pupil=dict(na=.8,power_W=.001,radial=12),
                      receivers=[dict(side="front",na=.8,jones=[[1,0],[0,0]])],
                      support_layers=[dict(n=[1.24,.12],thickness_nm=110)]),
            nodes=[dict(bath_W_K=.0001,expansion_K_inv=.001,dn_dK=.002)],bath_K=300,
            tolerance_K=1e-9,capacity_J_K=[.0001],times_s=[0,.5,1,1.5],power_scale=[[1],[0],[.1]])),
        "focus_loss": ("solve", "focus_loss", dict(source="synthetic immersed stack",
            wavelength_nm=532,rear_n=1.5,jones=[[.6,0],[0,.8]],near_nm=[[7,-9,-55]],
            glass_pupil=dict(na=1.4,inner_na=.2,power_W=.001,radial=16),
            support_layers=[dict(n=[1.24,.12],n_z=[1.29,.03],thickness_nm=110),
                            dict(n=1.42,thickness_nm=30)])),
        "phase_design": ("solve", "phase_design", dict(source="synthetic delay plate",
            stack=dict(substrate_n=1,layers=[dict(n=1,thickness_nm=80)]),
            bounds_nm=[[40,180]],tick_nm=2, targets=[
                dict(wavelength_nm=w, polarization="s",targets={"t.phase_rad":[6.283185307179586*120/w,.01],
                    "t.gd_fs":[120/299.792458,.01],"t.gdd_fs2":[0,.01],"T":[1,.001]})
                for w in (500,600)])),
        "film_phase": ("solve", "delay", dict(wavelength_nm=600, polarization="s",
            substrate_n=1, layers=[dict(n=2,thickness_nm=37.5)])),
        "delay_alias": ("solve", "delay", dict(
            frequency_Hz=[193000000000000,193370000000000,194000000000000,195000000000000],
            phase_turns=[.49,.119,.19,-.11], radius_turns=[.002]*4,
            delay_s=[-5e-12,5e-12], budget=1000)),
        "fiber_lines": ("solve", "touchstone", dict(
            source="synthetic pair", reference_ohm=50, points_nm=[[100,0]], distances_nm=[5000],
            parameters=dict(radius_nm=500, n_core=1.8, n_clad=1, modes=["HE11_x", "TE01"], length_nm=10000),
            lines=[dict(frequency_Hz=f, right="dark", left=dict(source="synthetic trace", samples=[
                dict(point_nm=[0,0], weight_nm2=10000, E_V_m=[[1,0],[0,0]], H_A_m=[[0,0],[.004,0]])]))
                   for f in ["135e12", "193e12"]])),
        "fiber_trace": ("solve", "touchstone", dict(
            source="synthetic sparse projection", frequency_Hz="193e12", reference_ohm=50,
            parameters=dict(radius_nm=500, n_core=1.8, n_clad=1, modes=["HE11_x", "TE01"], length_nm=10000),
            left=dict(source="synthetic tangential trace", samples=[
                dict(point_nm=[0,0], weight_nm2=10000, E_V_m=[[1,0],[0,0]], H_A_m=[[0,0],[.004,0]])]),
            right="dark")),
        "path_ports": ("solve", "touchstone", dict(
            source="synthetic circular guide", channels=["TE01-in", "TE01-out"],
            frequencies_Hz=["135e12", "193e12"], reference_ohm=50, model="fiber",
            parameters=dict(radius_nm=500, n_core=1.8, n_clad=1, branch="TE01", length_nm=10000))),
        "hybrid_loop": ("solve", "hybrid_facet", _guide_loop()),
        "hybrid_mechanics": ("solve", "hybrid_facet", _mechanics()),
        "hybrid_bend": ("solve", "hybrid_facet", dict(
            wavelength_nm=1550,offset_nm=[80,0],length_nm=900,slices=2,scale_nm=[160,160],terms=5,
            guide=dict(core_nm=[250,250],n_core=3.48,n_clad=1.44))),
        "hybrid_band": ("solve", "hybrid_facet", dict(
            source="synthetic square", frequencies_Hz=["194e12","193e12"], min_overlap=.95,
            parameters=dict(scale_nm=[160,160], terms=5, polarization="both",
                left=dict(core_nm=[250,250], n_core=3.48, n_clad=1.44),
                right=dict(core_nm=[250,250], n_core=3.48, n_clad=1.44)))),
        "hybrid_facet": ("solve", "hybrid_facet", dict(
            wavelength_nm=1550, scale_nm=[200,112], terms=6, polarization="Ex",
            left=dict(core_nm=[500,220], n_core=3.48, n_clad=1.44),
            right=dict(core_nm=[500,220], n_core=2.8, n_clad=1.44))),
        "open_facet": ("solve", "open_facet", dict(
            wavelength_nm=1550, scale_nm=[2300,2000], terms=7,
            left=dict(core_nm=[7000,5500], n_core=1.46, n_clad=1.45),
            right=dict(core_nm=[4800,4500], n_core=1.46, n_clad=1.45))),
        "open_path": ("solve", "open_path", dict(
            wavelengths_nm=[1548,1550,1552], n_core=3.48, n_clad=1.44, core_nm=[500,220],
            scale_nm=[200,112], polarization="Ex", length_nm=10000, min_overlap=.99)),
        "fiber_path": ("solve", "touchstone", dict(
            wavelengths_nm=[1500, 1550, 2200], radius_nm=500, n_core=1.8, n_clad=1,
            branch="TE01", length_nm=10000)),
        "vector_path": ("solve", "touchstone", dict(
            wavelengths_nm=[1000, 1050, 2500], reference_wavelength_nm=1000,
            spacing_nm=250, index_grid=[[1.5]*4 for _ in range(3)], count=2, order=0,
            length_nm=10000, relative_error=.01, n_eff_error=.001,
            error_source="synthetic PEC mode bounds")),
        "slab_path": ("solve", "slab_path", dict(
            wavelengths_nm=[1000, 1550], thickness_nm=500, n_core=2, n_clad=1.45,
            polarization="TE", order=1, length_nm=10000, alpha_power_m_inv=100)),
        "port_metric": ("solve", "touchstone", dict(
            source="synthetic overlapping channels", channels=["a","b"], reference_planes_nm=[0,0],
            phase="exp(-iwt)", power_unit="W", max_condition=20, gain_tolerance=1e-10,
            samples=[dict(frequency_Hz="193e12", S=[[[.5,0],[0,.1]],[[0,0],[.4,0]]],
                          incident_gram=[[[1,0],[0,.6]],[[0,-.6],[1,0]]],
                          outgoing_gram=[[[1,0],[.3,0]],[[.3,0],[1,0]]])])),
        "port_receiver": ("solve", "touchstone", dict(
            source="synthetic quadrature launch", channels=["L", "R"], reference_planes_nm=[0, 5000],
            phase="exp(-iwt)", power_unit="W", lines=[
                dict(frequency_Hz="193e12", incident=[[1,0],[0,1]]),
                dict(frequency_Hz="194e12", incident=[[2,0],[0,0]])],
            report=dict(basis="orthogonal_power_waves", phase="exp(-iwt)", power_unit="W",
                        uncovered=[dict(frequency_Hz="194e12", missing_channels=[["L", "R"]])],
                        samples=[dict(frequency_Hz="193e12", status="solved", passive=True,
                                      channels=["L", "R"], reference_planes_nm=[0, 5000], power_unit="W",
                                      S=[[[.5,0],[0,.5]],[[0,.5],[.5,0]]])]))),
        "touchstone": ("solve", "touchstone", dict(
            components=[dict(source="synthetic section A", kind="simulated",
                             channels=["L", "a"], reference_planes_nm=[0, 2000],
                             basis="orthogonal_power_waves", phase="exp(+iwt)",
                             text="# GHz S MA R 50\n193000 0 0 .8 -90 .8 -90 0 0\n194000 0 0 .8 0 .8 0 0 0"),
                        dict(source="synthetic section B", kind="simulated",
                             channels=["b", "R"], reference_planes_nm=[2000, 5000],
                             basis="orthogonal_power_waves", phase="exp(-iwt)",
                             text="# MHz S RI R 50\n193000000 0 0 .5 0 .5 0 0 0")],
            links=[dict(source="ideal matched splice", channels=["a", "b"], through=[1, 0])])),
        "line_segments": ("solve", "coatedsphere", None),
        "line_report": ("solve", "coatedsphere", None),
        "shared_counts": ("solve", "coatedsphere", dict(
            source="synthetic complementary gate records", kind="synthetic",
            candidates=dict(A=[".3", ".5", ".7"], B=[".7", ".5", ".3"], C=[".3", ".45", ".7"]),
            counts=[[300020, 700030], [500020, 500030], [700020, 300030]],
            nominal_counts=1000000, split_error=".0001", relative_error=".001",
            dark_means=[20, 30], dark_change=20, alpha=".01", unknown_labels=True,
            equal_dose=True, common_calibration=True, stable_source=True,
            known_dark=True, linear_poisson=True, unsaturated=True)),
        "jones_affine": ("solve","jones_affine",dict(
            source="synthetic simultaneous transfer", depth=24, channels=[
                dict(quantity="net_W", values=[12,13,8,7], errors=[.01]*4,
                     observations=[[0,13.6,.01],[1,10.2,.01]])])),
        "jones_invariant": ("solve","jones_invariant",dict(
            source="synthetic timing pilot and complementary gates",
            plateau_weight=.75, weight_radius=1/64, weight_pilot=[.75,1/256], depth=24,
            channels=[
                dict(quantity="net_W", values=[9,7,5,7], errors=[.001]*4,
                     observations=[[0,8.5,.001],[1,7.5,.001]]),
                dict(quantity="other_W", values=[5,6,5,4], errors=[.001]*4,
                     observations=[[0,5.25,.001],[1,5.75,.001]])])),
        "contrast_report": ("solve", "contrast_phase", dict(
            source="synthetic two-channel opposed phase frames", keys=["axial_N", "torque_Nm"],
            samples=[[[v*1e-24, v*1e-29] for v in (x, x+1, x, x-1)]
                     for x in (0, .25, .5, .75, 1)],
            phases_rad=[0, 3.141592653589793], offset_rad=[-.3, .3],
            readings=[[.3e-24, .9e-29], [.1e-24, .7e-29]], errors=[1e-25, 1e-30],
            tolerance=.001, max_splits=256)),
        "jones_table": ("solve","jones_table",_axial_example()),
        "jones_steps": ("solve","jones_interval",dict(
            source="synthetic mirror-symmetric transfer", depth=24, channels=[
                dict(quantity="torque_Nm", values=[10,11,10,9], errors=[.1]*4,
                     observations=[[0,11.1,0],[2,9.1,0]])])),
        "jones_common": ("solve","jones_interval",dict(
            source="synthetic opposed beam readings", depth=24, channels=[
                dict(quantity="axial_N", parity="odd", values=[1e-25,0,-1e-25,0],
                     errors=[1e-28]*4, reading=6e-26, error=1e-28),
                dict(quantity="torque_Nm", parity="even", values=[0,1e-27,0,-1e-27],
                     errors=[1e-31]*4, reading=8e-28, error=1e-31)])),
        "jones_interval": ("solve","jones_interval",dict(
            source="synthetic orthogonal axial pair", quantity="axial_N", parity="odd",
            values=[1e-25,0,-1.01e-25,0], errors=[2e-27]*4,
            center_rad=.1, half_width_rad=.2, resolution=1e-28)),
        "ramp_read": ("solve","pupil_moments",dict(
            source="synthetic triangular spectrum", kind="synthetic", risk=.01,
            independent=True, equal_gain=True, dark_free=True, stationary=True, unsaturated=True,
            bias_modes=[[.001,-.001]], states=[dict(
                edges_nm=[500,502], knots_nm=[500,501,502], density_W_nm=[0,.001,0],
                curvature_per_nm2=.02, cells=[dict(falling=dict(id="F",ports=[65000,35000]),
                                                  rising=dict(id="R",ports=[65000,35000]))])])),
        "drift_read": ("solve", "calibrate", _drift_example()),
        "ramp_dark": ("solve", "pupil_moments", dict(
            source="synthetic paired dark counts", kind="synthetic", risk=.01,
            independent=True, linear_poisson=True, stationary=True, unsaturated=True,
            gain_ratio=[1.09, 1.11], dark_factor=[.95, 1.05], bias_modes=[[.001, -.001]],
            states=[dict(edges_nm=[500,502], knots_nm=[500,501,502], density_W_nm=[0,.001,0],
                         curvature_per_nm2=.02, cells=[{
                             key:dict(id=key, ports=[1450000,825000],
                                      dark=dict(id="off-"+key, ports=[2800000,2000000], duration_ratio=4))
                             for key in ("falling", "rising")}])])),
        "plate_report": ("solve", "deposition", _plate_example()),
        "port_scan": ("solve", "port_measurements", dict(
            request=[dict(task="portfit", phase="exp(-iwt)", wave_unit="sqrt(W/m)", wavelength_nm=w,
                          source="synthetic phase step", channels=["A","B"], reference_planes_nm=[0,0],
                          trials=[dict(id="a"+str(w), incident=[[1,0],[0,0]], outgoing=[[0,0],[0,0]])],
                          holdout=[dict(id="b"+str(w), incident=[[0,0],[1,0]], outgoing=[[v,0],[0,0]])])
                     for w,v in ((500,.3),(501,-.3))],
            calibration="synthetic", radii={k+str(w):[.01,.01] for k in "ab" for w in (500,501)},
            modes=[], margin=1e-10, slope_per_Hz=.4e-12, local_pairs=True)),
        "port_report": ("solve", "port_measurements", dict(
            request=dict(task="portfit", phase="exp(-iwt)", wave_unit="sqrt(W/m)", wavelength_nm=500,
                         source="synthetic incompatible drives", channels=["L","R"], reference_planes_nm=[0,0],
                         trials=[dict(id="a", incident=[[1,0],[0,0]], outgoing=[[1,0],[0,0]])],
                         holdout=[dict(id="b", incident=[[0,0],[1,0]], outgoing=[[1,0],[0,0]])]),
            calibration="synthetic", radii=dict(a=[0,0], b=[0,0]), modes=[], margin=1e-10)),
        "color_report": ("solve", "color_report", _color_example()),
        "step_decay": ("solve", "step_decay", dict(
            readings_K=[3e-7, 3.5e-7, 3.75e-7], errors_K=[1e-12]*3,
            interval_s=5e-9, clock_radius=.001)),
        "step_train": ("solve", "step_decay", dict(
            readings_K=[3e-7, 3.5e-7, 3.75e-7, 3.875e-7, 3.9375e-7],
            errors_K=[1e-12]*5, interval_s=5e-9, clock_radius=.001)),
        "clock_report": ("solve","cooling_points",dict(
            source="synthetic delayed readout and independent pulse forecast",
            geometry=dict(length_m=1e-6,conductivity_W_mK=1.,capacity_J_m3K=1e6,order=32,
                          points_m=[[3e-7,5e-7,4e-7],[7e-7,5e-7,6e-7]],power_W=[1e-12,2e-12],
                          receivers_m=[[[0.,1e-6],[0.,1e-6],[0.,1.25e-7]],
                                       [[0.,1e-6],[0.,1e-6],[8.75e-7,1e-6]]]),
            training=dict(offsets_s=[0.,2e-9],history=[[0.,6e-9,.4],[11e-9,38e-9,1.3]],
                          gates=[[4e-9,0.],[12e-9,5e-9]]),
            bands_K=[[[1.8764e-8,1.8766e-8],[7.0571e-8,7.0573e-8]],
                     [[2.1585e-8,2.1588e-8],[8.9312e-8,8.9314e-8]]],
            forecast=dict(offsets_s=[1e-9,0.],history=[[0.,45e-9,1.]],gates=[[19e-9,13e-9]]),
            radius=.01,multiplier=[.99,1.01],resolution=1e-6,max_nodes=2048,padding_K=1e-18)),
        "cooling_points": ("solve","cooling_points",dict(
            source="synthetic pulsed point powers", length_m=1e-6, conductivity_W_mK=1.,
            capacity_J_m3K=1e6, order=32, points_m=[[3e-7,5e-7,4e-7],[7e-7,5e-7,6e-7]],
            power_W=[1e-12,2e-12], receivers_m=[[[0.,1e-6],[0.,1e-6],[0.,1.25e-7]],
                                               [[0.,1e-6],[0.,1e-6],[8.75e-7,1e-6]]],
            offsets_s=[0.,2e-9], history=[[0.,6e-9,.4],[11e-9,38e-9,1.3]],
            gates=[[4e-9,0.],[12e-9,5e-9],[19e-9,13e-9]])),
        "cooling_receiver": ("solve","cooling_receiver",dict(
            source="synthetic steady load switched off at t=0",power_W=[1e-12],
            length_m=1e-6,conductivity_W_mK=1.,capacity_J_m3K=1e6,order=32,clock_radius=.001,
            sources_m=[[[0.,1e-6],[0.,1e-6],[3e-7,5.5e-7]]],
            receivers_m=[[[0.,1e-6],[0.,1e-6],[0.,1.25e-7]],
                         [[0.,1e-6],[0.,1e-6],[8.75e-7,1e-6]]],
            gates=[dict(time_s=t,duration_s=8e-9) for t in (4e-9,12e-9,32e-9)])),
        "paired_curvature": ("solve","paired",dict(
            kind="synthetic",source="square law",budget_source="exact fractions",
            rows=[dict(A=x,B=x*x,error_A=0,error_B=0) for x in (.25,.5,.75)])),
        "spectral_centroid": ("infer","spectral_centroid",dict(
            source="two synthetic complementary ports",kind="synthetic",center_nm=532,half_nm=.05,
            counts=[500000023,500000031],dark_counts=[230,310],dark_duration_ratio=10,
            red_gain=[.999,1.001],efficiency_error=.001,split_error=.0001,alpha=.005,
            stable_dark=True,stationary=True,linear_poisson=True,unsaturated=True,power_response=True)),
        "probe_counts": ("calibrate","probe_counts",dict(
            source="synthetic constant Legendre pair",kind="synthetic",wavelength_nm=532,
            band_deg=[60,120],photons=10**6,alpha=.005,phase_error_rad=1e-5,
            stationary=True,balanced=True,unsaturated=True,poisson=True,orthonormal=True,equal_dark=True,
            counts=[[925010,325010,1025010,225010],[500010,500010,500010,500010]])),
        "port_groups": ("infer","port_groups",dict(
            source="two synthetic counters",kind="synthetic",alpha=.05,stationary=True,
            equal_duration=True,linear_poisson=True,unsaturated=True,segments=8,endpoints=True,
            objective=dict(coefficients=[.5,.5,0,0],error=0),
            groups=[dict(dark=100,full=100000100,signals=[
                dict(coefficients=[.5,.5,0,0],error=0,count=60000100,slope=.1),
                dict(coefficients=[.5,0,0,0],error=.001,count=50000100,slope=.1)]),
                    dict(dark=150,full=200000150,signals=[
                dict(coefficients=[.5,.5,0,0],error=0,count=120000150,slope=-.1)])])),
        "radial_forecast": ("predict","mie",dict(
            radius_nm=121,wavelength_nm=486,mean_index=[1.5,.01],gradients=[.009,.08],
            spin=1,counter=[0,1],irradiance_W_m2=1000,angles_deg=[0,17,45,83,90,129,164,180])),
        "graded_increment": ("compare","mie",dict(
            radius_nm=127,wavelength_nm=505,diameter_cells=6,axis=[-1,2,2],transverse=[2,1,0],
            gradients=[-.006],sampling="matched",relative=.05,
            resolution=dict(axial_N=1e-28,torque_Nm=1e-33,net_W=1e-18,other_W=1e-20),
            caps=dict(axial_N=3e-22,torque_Nm=1e-32,net_W=3e-17,other_W=1e-17),
            targets=[[[6.551645655462979e-20,1.6619553860067685e-27,6.199098747819881e-12,0.],
                      [6.55164565546295e-20,1.6619553860067764e-27,6.19909874781991e-12,0.]]])),
        "shell_study": ("compare","vector_shell",dict(
            source="synthetic non-axisymmetric shell", radius_nm=142.08, wavelength_nm=532,
            core=[1.5,.01], harmonics=[dict(order=1,amplitude=[.003,0],angle_deg=0)],
            beam=dict(spin=1,counter=[0,1],irradiance_W_m2=1000),
            coarse=dict(order=8,radial=10,polar=16,azimuth=33),
            fine=dict(order=10,radial=14,polar=22,azimuth=45),
            limits=dict(force_N=1e-28,torque_Nm=1e-33,net_W=1e-18,heat_W=1e-18,
                        mode_l1_W=1e-20,balance_W=1e-18))),
        "slit_polar": ("infer","radialsphere",None),
        "slit_polar_counts": ("solve","radialsphere",None),
        "slit_visible": ("compare","radialsphere",None),
        "slit_pair_force": ("compare","radialsphere",None),
        "slit_pole_ports": ("solve","radialsphere",None),
        "slit_counter": ("cycle","radialsphere",None),
        "slit_reference": ("calibrate","radialsphere",_reference_example()),
        "slit_monitor": ("solve","radialsphere",_monitor_example(force["study"])),
        "slit_counts": ("infer","radialsphere",_counts_example(force["study"])),
        "slit_direction": ("interval","radialsphere",_direction_example(force["study"])),
        "slit_force": ("assess","radialsphere",force),
        "slit_pairs": ("directions","radialsphere",dict(
            wavelength_nm=420,radius_nm=142.08,n=[1.5,.01],max_order=12,
            radius_error_nm=.02,index_radius=.0001414213562373095,
            slit_half_deg=.5,offset_limit_deg=.1,gain_error=.001,
            pairs=[dict(counter=[0,s],angle_deg=t) for s,t in ((-1,75),(-1,135),(1,75))])),
        "slit_family": ("bound","radialsphere",_family_example()),
        "slit_fit": ("fit","radialsphere",_fit_example()),
        "slit_replay": ("replay","radialsphere",_slit_example()),
        "complex_gain": ("compare","radialsphere",dict(
            source="synthetic receiver",gain_center=[1,0],gain_error=.01,
            readings=[dict(split=split,predicted=[0,1],observed=[0,value],error=.002)
                      for split,value in (("fit",1),("holdout",1.001))])),
        "analyzer_counts": ("compare","res2",dict(
            source="synthetic complementary counts",gain_ratio=[.8,1.2],dark_T=[0,0],dark_C=[0,0],
            readings=[counts("fit",100,100,share=[.4,.6]),
                      counts("holdout",80,100,share=[.5,.5]),
                      counts("holdout",120,100,share=[.5,.5])])),
        "analyzer_state": ("compare","res2",dict(
            source="synthetic stationary beam",full_T=[180,240],full_C=[180,240],
            dark_T=[0,10],dark_C=[0,10],
            readings=[counts("fit",150,50,analyzer_quv=[1,0,0]),
                      counts("fit",50,150,analyzer_quv=[-1,0,0]),
                      counts("holdout",100,100,analyzer_quv=[0,1,0])])),
        "sector_pupil": ("bounds","sector_pupil",dict(
            source="synthetic sectors",target_nm=532,pilot_nm=600,
            rotation_deg=[-20,20],chromatic_error=.01,
            rings=[dict(angle_deg=45,target=[dict(end_deg=180,incident_W=.5,T=.005),
                                           dict(end_deg=360,incident_W=.5,T=.085)],
                        pilot=[dict(pilot(1),end_deg=180),dict(pilot(.7),end_deg=360)])])),
        "pupil_channel_pair": ("solve","pupil_moments",None),
        "pupil_standard": ("solve","pupil_moments",_meter_example()),
        "pupil_moments": ("enclose","pupil_moments",dict(
            source="synthetic signed differential power",offsets_nm=[-24,-8,8,24],
            scale_nm=24,mixture_axes=[[1,0,0],[-1,0,0]],knot_fractions=[.25]*4,
            limits=[dict(component="Q",order=k,interval=[0,0]) for k in range(3)],
            response_W=[.012,-.012,.004,-.004,.006,-.006,.009,-.009])),
        "pupil_shift": ("bounds","pupil_shift",dict(
            source="synthetic sine pupil",target_nm=532,pilot_nm=600,
            shift_u=[-.003,.003],shift_v=[-.001,.001],chromatic_error=0,
            target=[dict(left,incident_W=.5,T=.005),dict(right,incident_W=.5,T=.085)],
            pilot=[dict(left,**pilot(1)),dict(right,**pilot(.7))])),
        "pupil_limits": ("bounds","voxfocus",dict(
            source="synthetic two-angle split pupil",shared_radial_mask=True,
            max_lost_fraction=.5,pilot_interval=[.45,.55],
            target=[dict(angle_deg=40,incident_W=1,transmitted_W=.1),
                    dict(angle_deg=50,incident_W=1,transmitted_W=.9)],
            pilot=[dict(angle_deg=40,incident_W=1,transmitted_W=.2),
                   dict(angle_deg=50,incident_W=2,transmitted_W=1.6)])),
        "paired": ("solve","paired",dict(
            source="synthetic",configuration_a="A",configuration_b="B",
            budget_source="exact control",kind="synthetic",gain_range=[0,2],offset_range=[-.25,.25],
            rows=[dict(id=key,A=a,B=b,error_A=0,error_B=0,split=split)
                  for key,a,b,split in (("center",.5,.5,"fit"),("left",.25,.375,"holdout"),
                                         ("right",.75,.875,"holdout"))])),
        "count_limits": ("solve","growthcover",dict(
            source="synthetic paired counts",kind="synthetic",alpha=.05,linear_poisson=True,
            frames=[dict(id="one",count=100,reference_count=4,unit_ratio=[50,50],
                         independent_dark_free=True)])),
        "partial_mueller": ("total_return","res2",dict(
            source="synthetic exact",elements=[0,0,.8,0,0,0],radius=0,
            stokes_quv=[0,.6,.8],unpolarized_return=5/9)),
        "mueller_holdout": ("compare","res2",dict(
            fit=dict(elements=[.8,.4,.5,.5,0,0],source="synthetic six entries",
                     entry_box=[[.8,.8],[0,.8],[.5,.5],[.5,.5],[0,0],[0,0]]),
            holdout=dict(source="synthetic independent",matched=True,saturated=False,
                         leak_over_parallel=[.05,.05],p=reading(.001,.7,.2),s=reading(.00025,.1,0)))),
        "ringgrid": ("map_rings","miefocus",dict(
            source="synthetic circular source",rings=[dict(rho_nm=1,z_nm=.5,watts=.001)],
            center_m=[0,0,0],axes_bench=ideal,absorbed_W=.001,
            grid=dict(frame="bench",shape=[2,2,1],origin_m=[-2e-9,-2e-9,0],
                      spacing_m=[2e-9,2e-9,1e-9]))),
        "guided_return": ("compare","guided_return",dict(
            source="synthetic weak pump, differential thermal and support phasors",
            size_m=[1e-4]*3,pump_m=[[9e-6,44e-6],[15e-6,61e-6]],
            probe_m=[[13e-6,36e-6],[20e-6,47e-6]],frequency_Hz=138349.64763236657,
            heat_W=[.0075,.006],force_N=[.0225/299792458,.018/299792458],bath_K=300.,
            material=dict(E_Pa=1e6,nu=0.,alpha_per_K=1.5e-8,density_kg_m3=1000.,
                          mass_per_s=19869.176531592202,conductivity_W_mK=100.,capacity_J_m3K=1e6),
            coating=dict(wavelength_nm=633.,substrate_n=1.52,reference_K=300.,valid_K=[290.,310.],
                         layers=[dict(n=1.9,thickness_nm=101.,dn_dK=1.5e-4,expansion_per_K=2e-5)]),
            coarse=dict(thermal_order=64,divisions=128,path_order=128,quadrature=8),
            limits=dict(absolute=1e-9,relative=.01))),
        "additivity": ("solve","additivity",dict(
            source="synthetic",reference="relative flux",wavelength_nm=525,
            equal_incoherent=True,unsaturated=True,knots=[[1,.005,0]],apparent_T=[.5])),
        "cubepolar": ("build","array_patch",dict(request=dict(
            task="array_patch",source="synthetic isolated two-layer patch",
            pixel_nm=35,wavelength_nm=532,periods=[2,1],angle_deg=-17,azimuth_deg=27,
            layers=[dict(indices=[[[1.6,.04],1]]),dict(indices=[[1,1.45]])],
            missing=[[1,0,0]],irradiance_W_m2=1000,
            receivers=[dict(axis=[0,0,1],x_axis=[1,0,0],distance_m=.1,
                            size_m=[.001,.001],reference_W=1e-16,nodes=4)]))),
        "standing": ("bounds","cubewave",dict(
            source="synthetic",axis=[0,0,1],ratio=1.,visibility=.5,
            device=dict(task="cubewave",pitch_nm=4,wavelength_nm=640,
                        cells=[dict(ijk=[0,0,0],n=[1.6,.04])],force_irradiance_W_m2=1000.)))
    }


def _meter_example():
    """A red tail mimics the in-band differential signal."""
    def pair(key,t,c,split="fit",**settings):
        return dict(id=key,T=t,C=c,split=split,
                    dark=dict(id="blocked"+key,T=0,C=0,duration_ratio=10),**settings)
    base = dict(kind="synthetic",independent_poisson=True,simultaneous=True,unsaturated=True)
    calibration = dict(base,source="synthetic power monitor",risk=.01,independent=True,
        stable_response=True,power_monitor=True,stable_dark=True,slope=[-.03,.03],amplitude=[.7,.9],
        frames=[pair("blue",800000,1000000,x=-1),pair("red",800000,1000000,x=1),
                pair("center",800000,1000000,"holdout",x=0)])
    guard = dict(base,source="synthetic line monitor",bands=["core","tail"],fixed_distribution=True,
        frames=[pair("g",10000,1000000,signal=[[0,0],[1,1]],reference=[[1,1],[1,1]]),
                pair("h",5000,1000000,"holdout",signal=[[0,0],[.5,.5]],reference=[[1,1],[1,1]])])
    lines = dict(guard=guard,guard_risk=.01,same_distribution=True,
        responses={key:dict(tail=[.4,1]) for key in ("a","b")},
        lines=dict(tail=dict(wavelength_nm=690,response_W=.8)))
    meter = dict(base,source="synthetic balanced two-port meter",risk=.01,stationary=True,
        stable_dark=True,balanced_gain=True,core_only=False,outside=lines,
        anchor_nm=532,scale_nm=24,offsets_nm=[-24,24],compensation_nm=450,
        mixture_axes=[[1,0,0],[-1,0,0]],knot_fractions=None,response_W=[-.004,.01,-.004,.01],
        frames=[pair(k,750000,250000,split,component="Q",order=0,visibility=[.5,.5])
                for k,split in (("a","fit"),("b","holdout"))])
    return dict(calibration=calibration,meter=meter)


def guide(name=None):
    """List entry points or read one bundled guide and a synthetic input."""
    records = _records()
    catalog = {key:dict(module="os_photonics."+key,function=fn,guide=file+".md",
                        requires_node=key in ("coating_record","coating_lot","cubepolar","field_csv","field_coupler","field_relay","screen_power","touchstone","fiber_lines","fiber_trace","path_ports","open_path","fiber_path","vector_path","slab_path","graded_increment","standing","slit_replay","slit_fit","slit_family","slit_pairs","slit_force","slit_direction","slit_counts","slit_monitor","slit_counter","slit_pair_force","slit_visible")) for key,(fn,file,_) in records.items()}
    catalog["wedge_lot"].update(requires_node=True, requires_python_packages=["numpy"])
    catalog["wedge_system"].update(requires_node=True, requires_python_packages=["numpy"])
    catalog["wedge"].update(requires_node=True, requires_python_packages=["numpy"])
    catalog["process_film"]["requires_node"] = True
    catalog["process_lots"]["requires_node"] = True
    catalog["plate_residual"]["requires_node"] = True
    catalog["film_seed"]["requires_node"] = True
    catalog["optics_coating"]["requires_node"] = True
    catalog["camera_readout"]["requires_node"] = True
    catalog["aperture_camera"]["requires_node"] = True
    catalog["coating_manifest"]["requires_node"] = True
    catalog["line_segments"]["requires_python_packages"] = ["python-flint"]
    catalog["line_report"]["requires_python_packages"] = ["python-flint"]
    catalog["order_bank"].update(requires_node=True, requires_python_packages=["numpy"])
    catalog["order_process"]["requires_python_packages"] = ["numpy"]
    catalog["sheet_edges"]["requires_python_packages"] = ["numpy"]
    catalog["sheet_open"]["requires_python_packages"] = ["numpy"]
    catalog["sheet_heat"]["requires_python_packages"] = ["numpy","scipy"]
    catalog["open_heat"]["requires_python_packages"] = ["numpy"]
    catalog["workflow"]["requires_python_packages"] = ["numpy"]
    catalog["yee3d"]["requires_python_packages"] = ["numpy"]
    catalog["open3d"]["requires_python_packages"] = ["numpy"]
    catalog["rcwa"]["requires_python_packages"] = ["numpy"]
    catalog["focus_feedback"]["requires_python_packages"] = ["numpy"]
    catalog["focus_loss"]["requires_python_packages"] = ["numpy"]
    catalog["open_facet"]["requires_python_packages"] = ["numpy"]
    catalog["hybrid_facet"]["requires_python_packages"] = ["numpy"]
    catalog["hybrid_loop"]["requires_python_packages"] = ["numpy","scipy","os-physics"]
    catalog["hybrid_mechanics"]["requires_python_packages"] = ["numpy"]
    catalog["port_metric"]["requires_python_packages"] = ["numpy"]
    catalog["hybrid_band"]["requires_python_packages"] = ["numpy"]
    catalog["hybrid_bend"]["requires_python_packages"] = ["numpy"]
    catalog["contrast_report"]["requires_python_packages"] = ["numpy"]
    catalog["jones_table"]["requires_python_packages"] = ["numpy"]
    catalog["drift_read"]["requires_python_packages"] = ["numpy", "scipy"]
    catalog["plate_report"]["requires_python_packages"] = ["numpy"]
    catalog["port_scan"]["requires_python_packages"] = ["numpy"]
    catalog["port_report"]["requires_python_packages"] = ["numpy"]
    catalog["clock_report"]["requires_python_packages"] = ["numpy"]
    catalog["cooling_points"]["requires_python_packages"] = ["numpy"]
    catalog["cooling_receiver"]["requires_python_packages"] = ["numpy"]
    catalog["radial_forecast"]["requires_python_packages"] = ["numpy"]
    catalog["graded_increment"]["requires_python_packages"] = ["numpy", "scipy"]
    catalog["shell_study"]["requires_python_packages"] = ["numpy", "scipy>=1.15"]
    catalog["guided_return"]["requires_python_packages"] = ["numpy", "scipy"]
    if name is None:
        return catalog
    if not isinstance(name,str) or name not in catalog:
        raise ValueError("choose a module from --python-guide")
    filename = catalog[name]["guide"]
    try:
        page = resources.files("os_photonics.guides").joinpath(filename)
    except ModuleNotFoundError:
        page = Path(__file__).resolve().parents[1]/"docs"/filename
    example = records[name][2]
    if name in ("line_segments","line_report","pupil_channel_pair","slit_counter","slit_polar","slit_polar_counts","slit_pole_ports","slit_pair_force"):
        # Keep all raw event counts out of unrelated guide lookups.
        example = json.loads(resources.files("os_photonics").joinpath(
            name+"_example.json").read_text(encoding="utf8"))
        if name=="slit_pair_force":
            example["family"] = json.loads(resources.files("os_photonics").joinpath(
                "slit_counter_example.json").read_text(encoding="utf8"))
    if name=="slit_visible":
        pair = guide("slit_pair_force")["example"]
        raw = pair["direct"]
        visible = ("source","wavelength_nm","irradiance_W_m2","readings","pilots",
                   "mask_monitor","drive","matched","stationary","ideal_steps",
                   "independent_poisson","field_margin","half_deg")
        annular = ("forward","backward","annuli_deg","ramps","legendre",
                   "annular_power","field_margin")
        def part(fields):
            return dict(alpha=raw["alpha"]/2,**{k:raw[k] for k in fields})
        example = dict(family=pair["family"],scans=[part(visible)],annuli=[part(annular)],
                       alpha=.05,matched=True,gain_radius=.001,annular_radius=0.,error=.0001001)
    return dict(catalog[name],example=example,markdown=page.read_text(encoding="utf8"))


def _slit_example():
    # Independent observations from benchmarks/slit_replay.py --example.
    return dict(
        source='synthetic DOP853 + 16-node slit, fixed uniform candidate',
        layers=[{'outer_nm': 71.05000000000001, 'n': [1.5000199255447673, 0.010048359362453659]}, {'outer_nm': 142.10000000000002, 'n': [1.5000199255447673, 0.010048359362453659]}],
        steps=256,
        max_order=12,
        force_irradiance_W_m2=1000,
        slit_half_deg=0.5,
        gain=[0.9995121939379903, -0.00041959506499841944],
        gain_center=[1, 0],
        gain_error=0.001,
        offset_deg=0.002216872197165858,
        offset_limit_deg=0.1,
        drift_limit_deg=0,
        amplitude_error=0.0001,
        force_error_N=3e-22,
        amplitude_margin=1e-07,
        force_margin_N=1e-28,
        exposures=[
            dict(id='532/1j',split='fit',wavelength_nm=532,counter=[0.0, 1.0],drift_deg=0,force_N=-1.6444083834507765e-22,
                 samples=[
                     {'angle_deg': 90, 'S1': [1.0518583812753621, -0.14338617106761845], 'S2': [-0.015003118865004706, -0.4795910215607111]},
                     {'angle_deg': 45, 'S1': [0.7716394845550676, -1.04975469665174], 'S2': [0.5603799932664828, -1.0031041080643794]},
                     {'angle_deg': 135, 'S1': [1.5171693924715035, 0.5959821358228754], 'S2': [-1.1054587452833864, -0.6433853813849209]},
                 ]),
            dict(id='532/(-0-1j)',split='fit',wavelength_nm=532,counter=[-0.0, -1.0],drift_deg=0,
                 samples=[
                     {'angle_deg': 45, 'S1': [0.5959821358228754, -1.5171693924715037], 'S2': [0.643385381384921, -1.1054587452833864]},
                     {'angle_deg': 135, 'S1': [-1.04975469665174, -0.7716394845550677], 'S2': [1.0031041080643797, 0.5603799932664828]},
                 ]),
            dict(id='488/1j',split='holdout',wavelength_nm=488,counter=[0.0, 1.0],drift_deg=0,force_N=-1.094441696784088e-19,
                 samples=[
                     {'angle_deg': 90, 'S1': [1.1086104962005034, -0.023211241122476325], 'S2': [0.22246962113445942, -0.7161851342882656]},
                     {'angle_deg': 45, 'S1': [0.9484031758434018, -1.4236063332259925], 'S2': [0.8266531285769286, -1.4042307478744784]},
                     {'angle_deg': 135, 'S1': [1.613836183659583, 1.079531185142971], 'S2': [-1.0810607436010424, -1.0889450805394962]},
                 ]),
            dict(id='488/(-0-1j)',split='holdout',wavelength_nm=488,counter=[-0.0, -1.0],drift_deg=0,
                 samples=[
                     {'angle_deg': 45, 'S1': [1.079531185142971, -1.613836183659583], 'S2': [1.0889450805394967, -1.0810607436010429]},
                     {'angle_deg': 135, 'S1': [-1.4236063332259925, -0.9484031758434014], 'S2': [1.4042307478744787, 0.8266531285769286]},
                 ]),
        ])


def _fit_example():
    q = _slit_example()
    for key in ("gain","offset_deg","drift_limit_deg","force_error_N","force_margin_N"):
        del q[key]
    q["layers"] = [dict(outer_nm=142.10,n=[1.5,.01])]
    q["exposures"] = q["exposures"][:1]
    del q["exposures"][0]["force_N"]
    return q


def _family_example():
    # Nonzero projections from benchmarks/slit_family.py --example.
    return dict(
        wavelength_nm=405,
        radius_nm=142.08,
        n=[1.5, 0.01],
        max_order=12,
        radius_error_nm=0.02,
        index_radius=0.0001414213562373095,
        source='synthetic graded target, independent radial propagation',
        slit_half_deg=0.5,
        offset_limit_deg=0.1,
        gain_error=0.001,
        margin=1e-07,
        error=0.0001,
        readings=[
            {'group': '0', 'angle_deg': 90, 'channel': 'S1', 'counter': [0, 1.0], 'observed': [0.8332950100915016, 0.4397747737515125], 'weight': [-0.45467525247265805, 0.026078628801990227]},
            {'group': '0', 'angle_deg': 90, 'channel': 'S2', 'counter': [0, 1.0], 'observed': [1.2132374191002118, -0.47205661730801235], 'weight': [0.07554615323798973, 0.1764212326967896]},
            {'group': '3', 'angle_deg': 45, 'channel': 'S1', 'counter': [0, -1.0], 'observed': [2.0865529203288773, -1.3641808075147486], 'weight': [-0.14092079493010112, 0.029614722822882862]},
            {'group': '3', 'angle_deg': 45, 'channel': 'S2', 'counter': [0, -1.0], 'observed': [1.62221642575025, -0.6343948120704392], 'weight': [0.1887351371320179, -0.08282160990437827]},
        ])


def _direction_example(study):
    weights = {
        10: [-0.13875997743155472, 0.0412209809769301],
        11: [0.1226433608477938, 0.2960872650937612],
        32: [-0.033267792101843954, -0.16221970434879457],
        33: [0.3495734625296447, -0.11051874287602001],
    }
    rows = [dict(study["readings"][i],weight=w) for i,w in weights.items()]
    return dict(study=dict(study,readings=rows,correlated=True,
                           offset_links={row["group"]:"common" for row in rows}),
                counter=[0,1],irradiance_W_m2=1000)


def _counts_example(study):
    # Fixed 10^12 counts-per-unit trial from benchmarks/slit_counts.py --export.
    q = _direction_example(study)
    counts = [
        [[4667200843748, 459766507055], [2276710125578, 2850257077798], [459764204411, 4667196260596], [2850254668138, 2276710371807]],
        [[2085109645687, 2145121540181], [1155934680166, 3074302639842], [2145122229568, 2085109729381], [3074297683290, 1155932774858]],
        [[2276712112581, 2850253880909], [459765387448, 4667197349495], [2850257545759, 2276708849326], [4667202031960, 459766930388]],
        [[3074299218228, 1155935161928], [2085109148201, 2145119752227], [1155934975886, 3074298186010], [2145123045148, 2085110282909]],
    ]
    for row,y in zip(q["study"]["readings"],counts):
        del row["observed"]
        row["frame"] = dict(reference=2,events_per_unit=10**12,counts=y,saturated=False)
    return dict(q,alpha=.05/3,stationary=True,independent_poisson=True,common_phase_deg=0)


def _monitor_example(study):
    q = _counts_example(study)
    q.update(alpha=.025,calibration=dict(labels=["all"]*4,mean_gain_error=.01,reference_zero_deg=.02))
    monitor = dict(source="synthetic exchanged beams",alpha=.025/3,
                   direct=[1200001961656,900000442529],swapped=[960000201921,719998482823],
                   dark=[360,715],dark_duration_ratio=10,power_response=[.999998,1.000002],
                   simultaneous=True,common_beam_ratio=True,stable_detectors=True,
                   unsaturated=True,poisson=True)
    return dict(monitor=monitor,receiver=q,alpha=.05)


def _reference_example():
    def frame(counts):
        return dict(reference=2,events_per_unit=10**11,counts=counts,saturated=False)
    return dict(source="synthetic coherent pilot",alpha=.05/6,
                left=frame([[443783911229, 55869327184], [256021840175, 229189033218], [60525342652, 409647673756], [248288694371, 236328146829]]),
                right=frame([[473614379765, 46399532911], [270444684748, 233939973051], [50266772659, 437181870576], [253433901029, 249640709695]]),
                slope=[-.25,.25],phase_rad=[-.1,.1],uniform_pilot=True,linear_profile=True,
                stationary=True,independent_poisson=True,shared_reference=True)

def _axial_example():
    from .jones_table import CONVENTION
    def diagonal(values):
        return [[[value if i == j else 0, 0] for j in range(4)] for i, value in enumerate(values)]

    forms = dict(axial_N=diagonal([1e-19]*2+[-1e-19]*2), torque_Nm=diagonal([0]*4),
                 net_W=diagonal([1e-11]*4), other_W=diagonal([1e-18]*4))
    table = dict(schema="axial-jones-1", convention=CONVENTION, source="synthetic diagonal response",
                 radius_nm=150, wavelength_nm=532, squared_norm=2, irradiance_W_m2=1000,
                 forms=forms, budget_source="illustrative exact matrices",
                 operator_error=dict.fromkeys(forms, 0))
    return dict(table=table, forward_fraction=[.49,.51], fraction_tolerance=1e-12,
                tolerance=dict(axial_N=1e-28, torque_Nm=1e-33, net_W=1e-18, other_W=1e-20))


def _drift_example():
    """Independent Airy version of the first aligned-noise trial."""
    from math import pi, sin, sqrt

    wavelengths = [400, 510, 565, 600, 810, 460, 720, 900]
    def reflectance(d, w):
        x = 9/16*sin(4*pi*d/w)**2
        return x/(1+x)

    p = [[reflectance(d, w) for w in wavelengths]+[0., 0.] for d in (150, 300, 450, 600)]
    b = [[.05, .12*(w-600)/300] for w in wavelengths]
    covariance = [[0.]*10 for _ in range(10)]
    for start, stop, rho in ((0, 5, .8), (5, 8, -.6)):
        for i in range(start, stop):
            for j in range(start, stop):
                covariance[i][j] = .75e-4*rho**abs(i-j)
    covariance[8][8] = covariance[9][9] = 1.5e-4
    observed = [r+.8*x-.6*y for r, (x, y) in zip(p[0], b)]
    change = .0005+.99*sqrt(.75e-4)
    return dict(source="synthetic 150 nm film with stable instrument and changing standards",
                kind="synthetic", predictions=p, observed=observed+[change, -change],
                covariance=covariance, coefficients=b+[[0., 0.]]*2,
                drift_coefficients=[[0., 0.]]*5+b[5:]+[b[0], b[3]],
                reference_changes=[[0., 0.]]*8+[[.0005, 0.], [0., .0005]],
                radius=1., tolerance=1e-7)


def _plate_example():
    from math import sqrt
    indices = [2.15,1.45]*8
    d = [510/4/sqrt(n*n-.5) for n in indices]
    lines = []
    for w,a,pol,eta,f in ((532,50,"p",.8,0),(650,40,"s",.4,.5),(800,45,"p",.2,1)):
        delta = .0001*(550-w) if w < 550 else .02*(550-w)/350
        lines.append(dict(id=str(w),wavelength_nm=w,angle_deg=a,polarization=pol,
                          qe=eta,power_W="1/3000",left=f,substrate_n=1.52,
                          indices=[n+delta for n in indices]))
    return dict(source="synthetic D510 strip",lines=lines,target="532",
                nominal_nm=d,slope_nm_mm=[.01*x for x in d],centers_mm=[-.7,.7],
                radius_mm=.3,x_mm=[-1,1],half_height_mm=.001,radius_y_mm=.0005,
                thickness_nm=[499500,500500],spatial_panels=64,order=8,
                depth_panels=2048,steps=24,ceiling=.08)

def _color_example():
    def row(name, ports):
        return dict(id=name, ports=list(ports), dark=dict(id="dark-"+name, duration_ratio=4,
                                                         ports=[800000000, 1200000000]))

    colors = [dict(samples=[row(name+str(i), sample) for i in range(2)],
                   reference=row(name+"-reference", [standard, 5300000000]),
                   reference_share=[.498, .502], gain=[.86, 1.14])
              for name, sample, standard in (("A", [7480000000, 3800000000], 5800000000),
                                              ("B", [3288800000, 6790000000], 4600000000))]
    return dict(source="synthetic expected counts at fixed dose", kind="synthetic",
                colors=colors, risk=.01, power_W=.001, reference_scale=[.995, 1.005],
                independent=True, stationary=True, linear_poisson=True, unsaturated=True,
                shared_ratio=True, matched_samples=True, shared_gain=True, panels=32)


def _patches():
    case = _aperture_return()
    def grid(z):
        return dict(frame=dict(case["frame"],origin_nm=[0,0,z]),shape=[1,1],dx_nm=200,dy_nm=200)
    case["screens"] = [dict(grid(z),r=[0,.2],t=[.8,0]) for z in (1000,2000,3000)]
    case["probes"] = [dict(grid(1500),gap=1,detector=dict(
        shape=[1,1],pitch_nm=[40,40],center_nm=[0,0],samples_per_axis=2))]
    return case


def _aperture_return():
    case = _aperture()
    screens = case.pop("steps")
    screens[-1].pop("detector")
    for screen in screens:
        screen.update(r=[0,.6], t=[.8,0])
    return dict(case, screens=screens, max_sweeps=12, tolerance_V_m=1e-12)


def _aperture_fringe():
    a, b = _aperture(), _aperture()
    b["steps"][0]["mask"] = [[[0, 1]]]
    return dict(source="synthetic quadrature arms", paths=[a, b], coherence=[0, .5])


def _camera_readout():
    case = _aperture_camera()
    case.update(source="synthetic displaced cell powers", samples_per_axis=2,
                geometry=dict(shape=[1,1],pitch_nm=[200,200],active_nm=[200,200],center_nm=[0,0]),
                modes=[dict(id="green",wavelength_nm=500,signed_W=[1e-12]*4),
                       dict(id="red",wavelength_nm=600,signed_W=[.8e-12]*4)],
                criterion=dict(holdout_ids=["blind"],max_chi2=4))
    return case


def _aperture_camera():
    def mode(name, wavelength):
        path = _aperture()
        path["plane"].update(wavelength_nm=wavelength, field_unit_v_m=20000)
        path["steps"][1]["frame"].update(u=[.8,0,-.6])
        return dict(id=name, path=path)

    calibration = dict(source="synthetic maps", kind="synthetic", instrument="camera",
                       exposure_s=.01, wavelength_nm=500, dark_id="dark", flat_id="flat",
                       dark_DN=[[10]], dark_sigma_DN=[[1]], flat_DN=[[110]], flat_sigma_DN=[[2]],
                       flat_W_m2=200, flat_sigma_W_m2=3, read_sigma_DN=[[1]],
                       electrons_per_DN=[[2]], saturation_DN=[[255]])
    return dict(source="synthetic tilted camera", modes=[mode("green",500),mode("red",600)],
                calibration=calibration, response=dict(instrument="camera", source="synthetic",
                                                       kind="synthetic", relative_DN_per_W=[[600,.5]]),
                observations=[dict(id="blind", source="generated", kind="synthetic",
                                   split="holdout", raw_DN=[[80]])])


def _aperture():
    return dict(
        source="synthetic tilted aperture and sensor",
        plane=dict(ex=[[[1,0]]], ey=[[[0,1]]], dx_nm=200, dy_nm=200,
                   wavelength_nm=500, field_unit_v_m=2),
        frame=dict(origin_nm=[0,0,0], u=[1,0,0], v=[0,1,0]),
        steps=[dict(frame=dict(origin_nm=[-80,-100,1060], u=[.8,0,-.6], v=[0,1,0]),
                    shape=[3,3], dx_nm=100, dy_nm=100, subcells=6),
               dict(frame=dict(origin_nm=[0,0,2000], u=[1,0,0], v=[0,1,0]),
                    shape=[1,1], dx_nm=100, dy_nm=100, subcells=4,
                    detector=dict(shape=[1,1], center_nm=[0,0], pitch_nm=[200,200],
                                  samples_per_axis=2))])


def _coating_record():
    def ray(w):
        return dict(wavelength_nm=w, angle_deg=0, polarization="s", power_W=.001)

    def candidate(d):
        layer = dict(material_id="H", n=2, thickness_nm=d, bounds_nm=[100, 350])
        return dict(id=f"D{d}", stack=dict(substrate_n=1, layers=[layer]))

    def reading(specimen, split, row):
        return dict(source="synthetic Airy", kind="synthetic", specimen=specimen, split=split,
                    instrument="ideal", wavelength_unit="nm", power_unit="percent", quantity="R",
                    text="wavelength,angle_deg,polarization,R,sigma_R\n"+row+"\n")

    target = dict(id="signal", quantity="T", limit=.9, direction="max", weight=1,
                  reduction="mean", samples=[dict(wavelength_nm=1200, angle_deg=0,
                                                 polarization="s", weight=1)])
    design = dict(task="design", source="synthetic", candidates=list(map(candidate, [150,300,450])),
                  allowed_materials=["H"], targets=[target], scenarios=[])
    specimens = [dict(id="glass", source="glass witness", substrate_n=1.5,
                      layers=[dict(index=0, scale=1)]),
                 dict(id="part", source="finished part", use_product=True)]
    receiver = dict(source="synthetic", calibration=dict(delta_chi2=1, specimens=specimens),
                    max_fit_chi2=1, max_holdout_chi2=4,
                    bands=[dict(id="pump", quantity="T", max=.7, rays=[ray(400)]),
                           dict(id="signal", quantity="T", min=.9, rays=[ray(1200)])])
    return dict(design=design, receiver=receiver, files=[
        reading("glass", "fit", "600,0,s,4,1"), reading("part", "holdout", "400,0,s,36,1")])

def _coating_lot():
    protocol = _coating_record()
    protocol["design"]["candidates"] = protocol["design"]["candidates"][:1]
    protocol["design"]["targets"][0]["limit"] = .6
    protocol["receiver"]["bands"][1]["min"] = .6
    part = protocol["files"].pop()
    other = dict(part, text=part["text"].replace(",36,1", ",0,1"))
    return dict(source="synthetic three-part lot", kind="synthetic",
                roster=["A", "B", "C"], min_pass=2, protocol=protocol,
                records={"A": dict(files=[part]), "B": dict(files=[other])})


def _coating_manifest():
    job = _coating_lot()
    records = job.pop("records")
    job.pop("roster")
    job["protocol"]["detector_files"] = {"pump": dict(
        source="reference", instrument="ideal", kind="synthetic", dark_A=0,
        saturation_A=.01, text="wavelength_nm,angle_deg,polarization,reference_W,raw_A\n400,0,s,.001,.001\n")}
    return dict(job, manifest="unit,spectrum\nA,a1\nB,b1\nC,c1\n",
                spectra={k.lower()+"1": r["files"][0] for k, r in records.items()},
                required_holdouts=["pump"], exposure_files=[
                    "unit,band,source,kind,saturated,raw_A,tolerance_A\n"
                    "A,pump,meter A,synthetic,false,.00064,.00001\n"])

def _mechanics():
    core = dict(core_nm=[250,250],n_core=3.48,n_clad=1.44)
    band = dict(source="synthetic clamped guide",frequencies_Hz=["194e12","193e12"],min_overlap=.95,
                parameters=dict(left=core.copy(),right=core.copy(),terms=5,scale_nm=[160,160],
                    polarization="both",layers=[dict(guide=core,length_nm=500,k_core=.01,shape=[2,1,2])]))
    samples = [[w,[[v if i==j else 0 for j in range(6)] for i in range(6)]]
               for w,v in [(1540,.1),(1560,.2)]]
    law = dict(source="synthetic bench tensor",samples=samples,
               strain=[[0,.001,0],[.001,0,0],[0,0,.002]])
    return dict(band=band,sections=[dict(face_m=[[0,0],[0,0],[0,1e-9]],photoelastic=law)])


def _guide_loop():
    import itertools
    case = _mechanics()
    law = case["sections"][0]["photoelastic"]
    law.pop("strain")
    # Independent synthetic calibration of normal components only.
    for _,coeff in law["samples"]:
        for i in range(3,6):
            coeff[i][i]=0
    nodes = [[x,y,z] for z in [0,500e-9] for y in [-125e-9,125e-9] for x in [-125e-9,125e-9]]
    cells = [[0,a,a+b,7] for a,b,c in itertools.permutations([1,2,4])]
    solid = dict(kind="solid",frame="bench",nodes_m=nodes,tetrahedra=cells,
                 fixed=[i for i in range(24) if i<12 or i%3!=2],
                 materials=[dict(E_Pa=7e10,nu=.25,alpha_per_K=2e-5)],material_ids=[0]*6)
    mechanics = dict(solid=solid,groups=[list(range(6))],laws=[law],strain_kind="elastic",
                     stress_free_K=300,tolerance_m=1e-18)
    receiver = dict(source="synthetic",channels=["left0","left1","right0","right1"],
                    reference_planes_nm=[0,0,500,500],phase="exp(-iwt)",power_unit="W",
                    lines=[dict(frequency_Hz=f,incident=[[.003,0],[0,0],[0,0],[0,0]])
                           for f in case["band"]["frequencies_Hz"]])
    settings = dict(materials=[dict(reference_K=300,valid_K=[299,340],dn_dK=.001,dk_dK=.0001)],
                    thermal=dict(k_W_mK=1,faces={"z-":dict(temperature_K=300)}),heat_fraction=.5,
                    target=dict(frame="bench",origin_m=[-125e-9,-125e-9,0],shape=[1,1,4],
                                spacing_m=[250e-9,250e-9,130e-9]),tolerance_K=1e-6,
                    mechanics=mechanics,max_steps=8,follow_exit=True)
    return dict(band=case["band"],settings=settings,receiver=receiver,
                physics_source="synthetic, tested with OS Physics 2ff79c8")


def _wedge():
    return dict(source="synthetic two-line wedge", substrate_n=1.5,
                substrate_thickness_nm=60000, wedge_deg=.08,
                slit_R_nm=[-20000,40000], slit_T_nm=[-12000,48000], atol_W=1e-9,
                beams=[dict(wavelength_nm=w, angle_deg=12, polarization=p, waist_nm=30000,
                            power_W=.0005) for w,p in [(532,"s"),(660,"p")]])


def _wedge_lot():
    plate = _wedge()
    plate.pop("source")
    plate["substrate_n"] = dict(source="synthetic",samples=[[500,1.501,0],[700,1.5,0]])
    spec = dict(source="synthetic two-site wedge", kind="synthetic", instrument="mock",
                batch="A", layers=[dict(material_id="H",thickness_nm=75)],
                back_layers=[dict(material_id="L",thickness_nm=90)], conditions=plate)
    constants = ("material_id,wavelength_nm,n,k\nH,500,2,.01\nH,700,1.95,.01\n"
                 "L,500,1.32,0\nL,700,1.31,0\n")
    thickness = ("site,x_mm,y_mm,weight,layer,material_id,thickness_nm\n"
                 "A,0,0,1,0,H,74\nA,0,0,1,1,L,90\n"
                 "B,1,0,1,0,H,77\nB,1,0,1,1,L,92\n")
    response = dict(source="synthetic",offsets_nm=[-2,0,2],rows=[
        dict(wavelength_nm=w,response_per_nm=[0,.4,0]) for w in [500,700]])
    return dict(spec=spec, constants_csv=constants, thickness_csv=thickness, coherence_range=[0,1],
                observations=[dict(id="o1",split="fit",site="A",port="T",response=response,
                                   bin_nm=[531,533],reading_W=.0002134,atol_W=.00000035),
                              dict(id="o2",split="holdout",site="B",port="T",response=response,
                                   bin_nm=[659,661],reading_W=.000222,atol_W=.000001)],
                channels=[dict(id="pump",port="T",weights=[1,0],max_W=.000367),
                          dict(id="signal",port="T",weights=[0,1],min_W=.000368)])


def _process_lots():
    ray = dict(wavelength_nm=600,angle_deg=0,polarization="s",weight=1)
    obs = dict(id="witness",device="coating",quantity="R",role="observe",samples=[ray])
    target = dict(obs,id="system",quantity="T",role="target",limits=[.6,.7])
    stack = dict(substrate_n=1,layers=[dict(material_id="H",thickness_nm=75,bounds_nm=[70,80])])
    job = dict(task="processcover",kind="synthetic",source="synthetic single film",
               layer_radius_nm=[5],resolution_nm=.25,min_pass=1,rows=[obs,target],
               stacks=[dict(id="coating",unit="part",axes=[0],stack=stack)])
    models = [dict(id=str(n),source="synthetic",indices={"H":n}) for n in (1.6,2)]
    lots = [dict(id=i,source="synthetic "+i,role=role,readings={"witness":dict(value=v,abs_error=.002)})
            for i,role,v in [("A","fit",.36),("B","fit",.358),("C","holdout",.359)]]
    return dict(job=job,models=models,lots=lots)
