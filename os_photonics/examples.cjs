"use strict";

// Public synthetic requests. Keep each independent of local files and network.
module.exports = {
  anisotropic: {"task":"anisotropic","wavelength_nm":600,"substrate_n":1,"layers":[{"n_u":2,"n_v":1,"axis_deg":45,"thickness_nm":300}]},
  backside: {"task":"backside","wavelength_nm":600,"polarization":"s","substrate_n":1.5,"substrate_thickness_nm":1000000,"coherence":0},
  beam: {"task":"beam","stack":{"substrate_n":1.5},"source":"synthetic","rays":[{"wavelength_nm":532,"angle_deg":45,"polarization":"p","band":"pump","point_m":[0,0,0],"power_W":1}]},
  calibrate: {"task":"calibrate","delta_chi2":1,"candidates":[{"substrate_n":1,"layers":[]}],"observations":[{"split":"fit","id":"a","kind":"synthetic","specimen":"air","instrument":"ideal","quantity":"R","value":0,"sigma":0.01,"source":"analytic","samples":[{"wavelength_nm":500,"angle_deg":0,"polarization":"s","weight":1}]}]},
  cellheat: {"task":"cellheat","source":"synthetic","device":{"wavelength_nm":532,"pitch_nm":20,"indices":[[1.5,[1.5,0.04]],[1,1.5]]},"irradiance_W_m2":1000000,"width_m":0.001,"origin_m":[0,0,0],"axes_bench":[[1,0,0],[0,1,0],[0,0,1]]},
  channel: {"task":"channel","wavelength_nm":1000,"spacing_nm":500,"n_clad":1.45,"index_grid":[[1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45],[1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45],[1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45],[1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45],[1.45,1.45,1.45,1.45,1.45,1.47,1.47,1.47,1.47,1.47,1.45,1.45,1.45,1.45,1.45],[1.45,1.45,1.45,1.45,1.47,1.47,1.47,1.47,1.47,1.47,1.47,1.45,1.45,1.45,1.45],[1.45,1.45,1.45,1.45,1.47,1.47,1.47,1.47,1.47,1.47,1.47,1.45,1.45,1.45,1.45],[1.45,1.45,1.45,1.45,1.47,1.47,1.47,1.47,1.47,1.47,1.47,1.45,1.45,1.45,1.45],[1.45,1.45,1.45,1.45,1.47,1.47,1.47,1.47,1.47,1.47,1.47,1.45,1.45,1.45,1.45],[1.45,1.45,1.45,1.45,1.47,1.47,1.47,1.47,1.47,1.47,1.47,1.45,1.45,1.45,1.45],[1.45,1.45,1.45,1.45,1.45,1.47,1.47,1.47,1.47,1.47,1.45,1.45,1.45,1.45,1.45],[1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45],[1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45],[1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45],[1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45,1.45]],"count":1},
  convergence: {"task":"convergence","device":{"wavelength_nm":532,"period_nm":800,"thickness_nm":180,"fill":0.5,"ridge_n":1.8,"groove_n":1,"substrate_n":1.5},"harmonics":[3,4,5],"slices":[20,40,80],"power_atol":0.01,"amplitude_atol":0.01},
  delay: {"task":"delay","wavelength_nm":600,"polarization":"s","substrate_n":1,"layers":[{"n":1,"thickness_nm":300}]},
  dispersion: {"task":"dispersion","wavelengths_nm":[950,1000,1050],"thickness_nm":500,"n_core":2,"n_clad":1.45,"polarization":"TE","order":0},
  farfield: {"task":"farfield","wavelength_nm":500,"dx_nm":250,"dy_nm":250,"field":[[[1,0],[1,0]]],"directions":[[0,0]]},
  film: {"task":"film","wavelength_nm":532,"angle_deg":45,"polarization":"s","substrate_n":1.5,"layers":[{"n":[2,0.3],"thickness_nm":80}]},
  finite: {"task":"finite","wavelength_nm":532,"pitch_nm":20,"indices":[[1.5,[1.5,0.04]],[1,1.5]]},
  focus: {"task":"focus","wavelength_nm":500,"n":1,"na":0.8,"focal_length_nm":10000,"ex":[[[1,0],[1,0],[1,0],[1,0]]],"ey":[[[0,0],[0,0],[0,0],[0,0]]],"points_nm":[[0,0,0]]},
  grating: {"task":"grating","wavelength_nm":532,"period_nm":800,"thickness_nm":180,"fill":0.5,"ridge_n":1.8,"groove_n":1,"substrate_n":1.5},
  modes: {"task":"modes","wavelength_nm":1000,"n_core":2,"n_clad":1.45,"thickness_nm":500,"polarization":"TE","x_nm":[-250,0,250]},
  multiport: {"task":"multiport","wavelength_nm":1000,"channels":["left:TE0","right:TE0"],"source":"synthetic","trials":[{"incident":[[1,0],[0,0]],"outgoing":[[0,0],[1,0]]},{"incident":[[0,0],[1,0]],"outgoing":[[1,0],[0,0]]}]},
  oblique: {"task":"oblique","wavelength_nm":600,"angle_deg":35,"substrate_n":1.5,"layers":[{"n_o":1.5,"n_e":1.7,"axis":[1,1,1],"thickness_nm":100}]},
  ports: {"task":"ports","wavelength_nm":1000,"basis":"TE0","sections":[{"beta_rad_m":6283185.307179586,"length_nm":250}]},
  response: {"task":"response","device":{"task":"film","substrate_n":1.5},"source":"synthetic","channels":[{"angle_deg":0,"polarization":"p"}],"wavelengths_nm":[400,600]},
  stokes: {"task":"stokes","wavelength_nm":600,"substrate_n":1,"stokes_W":[1,0,0,1]},
  thermo: {"task":"thermo","stack":{"substrate_n":1.5,"layers":[{"n":1.5,"thickness_nm":100,"dn_dK":0.0001,"expansion_per_K":0.00001}]},"points_m":[[0,0,0],[1,0,0],[0.001,0,0]],"reference_K":300,"max_distance_m":1e-9,"wavelength_nm":500,"angle_deg":0,"polarization":"s","surface":{"operation":"surface","frame":"bench","source":"synthetic","covered_indices":[0,2],"uncovered_indices":[1],"distance_m":[0,0],"projected_m":[[0,0,0],[0.001,0,0]],"temperature_K":[300,310],"displacement_m":[[0,0,1.25e-7],[0,0,0]]}},
  tm: {"task":"tm","wavelength_nm":532,"period_nm":800,"thickness_nm":180,"fill":0.5,"ridge_n":1.8,"groove_n":1,"substrate_n":1.5},
  tolerance: {"task":"tolerance","wavelength_nm":532,"polarization":"s","substrate_n":1.5,"layers":[{"n":2,"thickness_nm":60}]},
  waves: {"task":"waves","wavelength_nm":500,"dx_nm":200,"dy_nm":200,"z_nm":125,"field":[[[1,0]]]},
};
