'use strict';
const cone=require('../os_photonics/cone.cjs');
const film=require('../os_photonics/film.cjs');
function near(a,b,tol=2e-11) {
  if (Array.isArray(b)) {
    if (a.length!==b.length) throw Error('shape mismatch');
    b.forEach((x,i)=>near(a[i],x,tol));
  } else if (!Number.isFinite(a) || Math.abs(a-b)>tol) throw Error('expected '+b+', got '+a);
}
const line={band:'pump',wavelength_nm:532,stokes_W:[1,1,0,0]};
const base={source:'synthetic',stack:{substrate_n:1.5},tilt_deg:Math.atan(1.5)*180/Math.PI,
  half_angle_deg:0,lines:[line]};
const run=opts=>cone({...base,...opts});
const Rs=(1.25/3.25)**2;
near(run({}).bands.pump.reflected_W,0);
near(run({azimuth_deg:90}).bands.pump.reflected_W,Rs);
near(run({azimuth_deg:45,lines:[{...line,stokes_W:[1,0,1,0]}]}).bands.pump.reflected_W,0);
near(run({lines:[{...line,stokes_W:[1,0.4,0,0]}]}).bands.pump.reflected_W,0.3*Rs);

// Reflection flips circular Stokes V in the outgoing right-handed basis.
// The laboratory transverse correlation maintains the original sign.
const circular=run({tilt_deg:0,lines:[{...line,stokes_W:[1,0,0,1]}],
  baselines_nm:[[0,0,0],[0,0,133]]}).lines[0];
near(circular.samples[0].reflected_stokes_W,[0.04,0,0,-0.04]);
near(circular.correlations[0].reflected_W[0][1],[0,0.02]);
near(circular.correlations[1].reflected_W[0][0],[0,-0.02]);
near(circular.correlations[1].incident_W[0][0],[0,0.5]);

// Four azimuths on one ring give two pure p rays and two pure s rays.
// At a half transverse period x and y contributions cancel in the trace.
const ring=run({tilt_deg:0,half_angle_deg:45,rings:1,azimuths:4,
  angle_limits_deg:[0,25],baselines_nm:[[532,0,0]]});
const [p,s]=['p','s'].map(polarization=>film({wavelength_nm:532,angle_deg:30,
  substrate_n:1.5,polarization}));
near(ring.bands.pump.reflected_W,(p.R+s.R)/2);
near(ring.lines[0].samples.map(v=>v.incident_stokes_W[1]),[0.25,-0.25,0.25,-0.25]);
near(ring.angle_range_deg,[0,45]);
near(ring.angular_margins_deg,[0,-20]);
near(ring.bands.pump.outside_limits_W,1);
const matrix=ring.lines[0].correlations[0].incident_W;
for (const i of [0,1]) near(matrix[0][0][i]+matrix[1][1][i]+matrix[2][2][i],0);

// Gaussian pupil, absorptive synthetic stack and independent wavelength bins.
const trial=run({tilt_deg:45,half_angle_deg:8,rings:3,azimuths:12,edge_irradiance:0.2,
  stack:{substrate_n:1.5,layers:[{n:[2,0.15],thickness_nm:80}]},
  lines:[line,{...line,band:'signal',wavelength_nm:600,stokes_W:[2,0,0,0]},
    {...line,band:'signal',wavelength_nm:700,stokes_W:[3,0,0,0]}]});
near(trial.angle_range_deg,[37,53]);
near(trial.bands.signal.incident_W,5);
near(trial.bands.signal.balance_error_W,0);
near(trial.bands.pump.balance_error_W,0);
for (const m of trial.lines[0].samples) {
  const [I,Q,U,V]=m.transmitted_stokes_W;
  near(Math.hypot(Q,U,V),I);
  near(I,m.transmitted_W);
}
const internal=run({tilt_deg:60,stack:{incident_n:1.5,substrate_n:1}});
near(internal.bands.pump.reflected_W,1);
if (internal.lines[0].samples[0].transmitted_stokes_W!==null) throw Error('evanescent ray');

for (const invalid of [{lines:[{...line,stokes_W:[1,1,1,0]}]},
    {half_angle_deg:45},{edge_irradiance:0},{rings:0},{baselines_nm:[[0,0]]}]) {
  let threw=false;
  try { run(invalid); } catch { threw=true; }
  if (!threw) throw Error('invalid input accepted');
}

// Empirical directions match a generated ring after an overall 3x
// power scaling. Reconstruct the transported lab input independently.
const synthetic={source:'analytic fixture',kind:'synthetic',edges_deg:[0,30,90],
  samples:ring.lines[0].samples.map(({k})=>({...line,k,stokes_W:[0.75,0.75,0,0]}))};
const comparison=run({tilt_deg:0,half_angle_deg:45,rings:1,azimuths:4,
  empirical:synthetic,baselines_nm:[[532,0,0]]}).comparison;
const matched=comparison.bands.pump.matched;
near(matched.empirical_angles.histogram_W,[0,3]);
near(matched.empirical_angles.mean_deg,30);
near(matched.empirical_angles.std_deg,0);
near(matched.reflection_shift,0);
near(matched.transmission_shift,0);
near(matched.empirical.reflected_W,3*ring.bands.pump.reflected_W);
near(comparison.lines[0].correlations[0].incident_W,
  matrix.map(row=>row.map(z=>z.map(x=>3*x))));

// At Brewster incidence the second row is s polarized and reflects.
// Out-of-spectrum and rear rays stay visible and cannot bias the fit.
const measured={...synthetic,samples:[
  {...line,k:[0,0,1]},
  {...line,k:[0,0,1],stokes_W:[3,-3,0,0]},
  {...line,k:[0,0,1],wavelength_nm:700},
  {...line,k:[0,0,-1]},
  {...line,k:[0,0,1],band:'aux'}]};
const partial=run({empirical:measured,summary:true,
  lines:[line,{...line,wavelength_nm:633},{...line,band:'probe'}]}).comparison;
near(partial.bands.pump.coverage.empirical_fraction,4/6);
near(partial.bands.pump.coverage.nominal_fraction,0.5);
near(partial.bands.pump.matched.reflection_shift,0.75*Rs);
near(partial.missing_nominal_indices,[1,2]);
near(partial.uncovered.map(r=>r.index),[2,3,4]);
if (partial.bands.aux.matched!==null || partial.bands.probe.matched!==null ||
    partial.lines[0].samples!==null) throw Error('unmatched band or summary');

const offAxis=run({tilt_deg:0,half_angle_deg:10,empirical:synthetic}).comparison;
near(offAxis.bands.pump.matched.empirical_angles.outside_cone_W,3);
for (const patch of [{source:''},{kind:'unknown'},{edges_deg:[10,90]},
  {samples:[{...line,k:[1,1,1]}]},{samples:[{...line,k:[0,0,1],stokes_W:[1,2,0,0]}]}]) {
  let threw=false;
  try { run({empirical:{...synthetic,...patch}}); } catch { threw=true; }
  if (!threw) throw Error('invalid empirical data accepted');
}
