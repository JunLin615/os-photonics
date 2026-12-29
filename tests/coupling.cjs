'use strict';

const channel = require('../os_photonics/channel.cjs');
const coupling = require('../os_photonics/coupling.cjs');
function near(x,y,tol=1e-11) {
  if (!Number.isFinite(x) || Math.abs(x-y)>tol) throw Error(x+' differs from '+y);
}
function check(ok) {
  if (!ok) throw Error('unexpected projection diagnostic');
}
const grid = f => Array.from({length:15},(_,j) => Array.from({length:15},(_,i) => f(i-7,j-7)));
const base = {wavelength_nm:1000,spacing_nm:500,n_clad:1.45,count:3,
  index_grid:grid((x,y) => Math.hypot(x,y)<4 ? 1.47 : 1.45)};
const basis = channel(base).modes;
check(basis.length === 3);

// Complex superposition of orthogonal modes with unequal weights.
const field = grid((x,y) => [3*basis[0].field_m_inv[y+7][x+7],4*basis[1].field_m_inv[y+7][x+7]]);
const [aligned,blocked] = coupling({...base,field,cases:[{}, {offset_nm:[10000,0]}]}).cases;
near(aligned.modes[0].amplitude[0],0.6);
near(aligned.modes[1].amplitude[1],0.8);
near(aligned.modes[2].fraction,0);
near(aligned.coupled_fraction,1);
near(blocked.window_loss,1);
check(blocked.conditional_fraction === null);

// A translated point probe directly samples the modal envelope. Tilt
// changes its phase and a half-cell shift splits its amplitude equally.
const point = grid((x,y) => [Number(x===0 && y===0),0]);
const [probe,split,stopped] = coupling({...base,field:point,cases:[
  {offset_nm:[500,-1000],direction_cosines:[0.05,0.02]},
  {offset_nm:[-250,0]},
  {offset_nm:[500,0],aperture_radius_nm:250}
]}).cases;
const phi = Math.PI*1.45*(0.05-2*0.02);
const value = basis[0].field_m_inv[5][8]*500e-9;
near(probe.modes[0].amplitude[0],value*Math.cos(phi));
near(probe.modes[0].amplitude[1],value*Math.sin(phi));
near(probe.modes[0].decimation_delta,15*value**2);
near(split.interpolation_loss,0.5);
near(split.modes[0].amplitude[0],250e-9*(basis[0].field_m_inv[7][6]+basis[0].field_m_inv[7][7]));
near(stopped.aperture_loss,1);
near(stopped.coupled_fraction,0);

// Exact cancellation of a phase ramp, including global phase.
const ramp = grid((x,y) => {
  const a = -Math.PI*1.45*0.1*x;
  const f = basis[0].field_m_inv[y+7][x+7];
  return [f*Math.cos(a),f*Math.sin(a)];
});
const [off,on] = coupling({...base,field:ramp,cases:[{}, {direction_cosines:[0.1,0]}]}).cases;
check(off.modes[0].fraction<0.95);
near(on.modes[0].amplitude[0],1);
near(on.modes[0].amplitude[1],0);
const unresolved = coupling({...base,field,max_iterations:1});
check(unresolved.cases[0].coupled_fraction === null);
for (const options of [{field:[]},{field:grid(() => [0,0])},{cases:[{direction_cosines:[0.8,0]}]},
                       {cases:[{offset_nm:[0]}]},{cases:[{aperture_radius_nm:-1}]}]) {
  let failed = false;
  try { coupling({...base,count:1,field,...options}); }
  catch(e) { failed = e instanceof TypeError || e instanceof RangeError; }
  check(failed);
}
