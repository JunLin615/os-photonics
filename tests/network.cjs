'use strict';

const network = require('../os_photonics/network.cjs');
function near(x,y,tol=1e-11) {
  if (!Number.isFinite(x) || Math.abs(x-y)>tol) throw Error(x+' differs from '+y);
}
function check(ok) {
  if (!ok) throw Error('unexpected network diagnostic');
}
const z = [0,0];
const row = (wavelength_nm,t) => ({wavelength_nm,S:[[z,t],[t,z]]});
const base = {source:'synthetic',kind:'synthetic',channels:['L TE0','R TE0'],
  reference_planes_nm:[0,3000],wavelengths_nm:[550],
  samples:[row(500,[1,0]),row(600,[0,1])]};
const linear = network({...base,holdout:[row(550,[0.4,0.5])]});
near(linear.predictions[0].S[1][0][0],0.5);
near(linear.predictions[0].S[1][0][1],0.5);
near(linear.heldout_rms_complex,0.1/Math.SQRT2);
near(linear.validation[0].errors[0][1].power_delta,0.09);
check(linear.validation[0].errors[0][0].phase_delta_rad===null);
check(linear.intervals[0].phase_status[1][0]==='large_step');
check(linear.intervals[0].passivity_certified);

// Vacuum path has equal endpoint phase after a hidden full turn.
// Known one-way port delays recover the analytic interior complex field.
function vacuum(w) {
  const phase = 2*Math.PI*3000/w;
  return row(w,[Math.cos(phase),Math.sin(phase)]);
}
const path = {...base,samples:[vacuum(500),vacuum(600)],holdout:[vacuum(541)]};
const alias = network(path);
check(alias.intervals[0].phase_status[0][1]==='unchecked_turns');
check(alias.heldout_rms_complex>1);
const known = network({...path,reference_delays_fs:[1000/299.792458,2000/299.792458]});
near(known.heldout_rms_complex,0);
near(known.predictions[0].S[1][0][1],vacuum(550).S[1][0][1]);
check(known.predictions[0].unitary);

// Interior Hermite reconstruction of a complex quadratic on uneven knots.
const curved = w => row(w,[((w-550)/200)**2,(w-400)/500]);
const polynomial = network({...base,samples:[410,500,620,680].map(curved),
  wavelengths_nm:[500,533,620],holdout:[curved(577)]});
near(polynomial.heldout_rms_complex,0);
check(polynomial.predictions[0].exact && !polynomial.predictions[1].exact);

// Passive knots alone do not guarantee a passive interpolant.
const bump = network({...base,samples:[0.8,1,1,0.8].map((x,j) => row(400+j*100,[x,0]))});
check(bump.fit_checks.every(c => c.passive));
near(bump.predictions[0].max_power_gain,1.025**2);
check(!bump.intervals[1].passivity_certified && !bump.intervals[1].midpoint_check.passive);
check(bump.intervals[1].gain_upper_bound >= bump.predictions[0].max_power_gain);
for (const options of [{wavelengths_nm:[499]}, {holdout:[vacuum(660)]},
  {holdout:[vacuum(500)]}, {reference_planes_nm:null}, {samples:[vacuum(600),vacuum(500)]},
  {holdout:[{...vacuum(550),channels:['R TE0','L TE0']}]},
  {samples:[vacuum(500),{wavelength_nm:600,S:[[0,1],[1,0]]}]}]) {
  let failed = false;
  try { network({...base,...options}); } catch(e) { failed = e instanceof RangeError || e instanceof TypeError; }
  check(failed);
}


// Passive open-loop data with a small holdout discrepancy. A matched
// return phase near a pole amplifies that discrepancy even with tiny residuals.
const one = [1,0], I = [[one,z],[z,one]];
const reflect = (wavelength_nm,r) => ({wavelength_nm,S:[[[r,0],z],[z,z]]});
const feedback = {source:'synthetic return',return_matrix:[[one,z],[z,z]],drive:[one,z]};
const nearPole = network({...base,feedback,
  samples:[reflect(500,0.999999),reflect(600,0.999999)],holdout:[reflect(550,0.999998)]});
check(nearPole.intervals[0].passivity_certified);
near(nearPole.heldout_rms_complex,5e-7);
near(nearPole.validation[0].feedback_deltas.incident_norm/5e5,1,1e-9);
check(nearPole.predictions[0].feedback.relative_residual<1e-14);

function loop(F,drive=[z,one]) {
  return network({...base,feedback:{...feedback,return_matrix:F,drive},
    samples:[500,600].map(wavelength_nm => ({wavelength_nm,S:I}))}).predictions[0].feedback;
}
const dark = loop([[[1-1e-9,0],z],[z,z]]);
near(dark.drive_gain,1);
near(dark.inverse_gain/1e9,1,1e-6);
check(dark.condition_number>1e8);
const scalar = loop([[[0.999,0],z],[z,[0.999,0]]]);
near(scalar.condition_number,1);
near(scalar.inverse_gain,1000,1e-9);

// Non-normal passive Jordan feedback. Both eigenvalues are 0.9,
// but the inverse norm exceeds 10. The inverse is [[10,18i],[0,10]].
const jordan = loop([[[0.9,0],[0,0.18]],[z,[0.9,0]]]);
near(jordan.incident[0][1],18);
near(jordan.incident[1][0],10);
near(jordan.inverse_gain,9+Math.sqrt(181));
near(jordan.condition_number,jordan.inverse_gain**2/100);
check(jordan.relative_residual<1e-14);
const swapped = loop([[one,[0,-1]],[[-1,0],one]]);
near(swapped.incident[0][0],1);
near(swapped.incident[1][0],0);
for (const g of [1,1-Number.EPSILON]) {
  const pole = loop([[[g,0],z],[z,z]]);
  check(pole.status==='unresolved' && pole.outgoing===null && pole.inverse_gain===null);
}
check(!('feedback' in linear.predictions[0]));
for (const bad of [{drive:[z,z]},{source:''},{return_matrix:[[0,0],[0,0]]}]) {
  let failed = false;
  try { network({...base,feedback:{...feedback,...bad}}); } catch (e) { failed=e instanceof TypeError; }
  check(failed);
}

// FS and SF differ. A through device returns outgoing port 0 to input 1.
const through = network({...base,feedback:{...feedback,
  return_matrix:[[z,z],[[0.5,0],z]],drive:[z,one]},
  samples:[500,600].map(wavelength_nm => ({wavelength_nm,S:[[z,one],[one,z]]}))});
near(through.predictions[0].feedback.incident[1][0],2);
near(through.predictions[0].feedback.outgoing[0][0],2);
