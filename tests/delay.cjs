'use strict';
const delay = require('../os_photonics/delay.cjs');
const c = 299.792458;
const base = {wavelength_nm:600, substrate_n:1, polarization:'s'};
function near(actual, expected, atol) {
  if (!Number.isFinite(actual) || Math.abs(actual-expected)>atol)
    throw Error('expected '+expected+', got '+actual);
}
function check(ok) { if (!ok) throw Error('delay assertion failed'); }

// The transmitted phase crosses the branch cut at pi.
const matched = delay({...base,layers:[{n:1,thickness_nm:300}]});
near(matched.t.gd_fs,300/c,1e-11);
near(matched.t.gdd_fs2,0,2e-9);
check(matched.r.status==='undefined_phase' && matched.r.gd_fs===null);
const mirror = delay({...base,substrate_n:1.5,layers:[{n:1,thickness_nm:300}]});
near(mirror.r.gd_fs,600/c,1e-11);
near(mirror.r.gdd_fs2,0,2e-9);

// Symmetric lossless etalon, t proportional to exp(i delta)/(1-p exp(2i delta)).
// The phase of r differs by a constant away from the reflection zeros.
const n = 2, d = 37.5, time = n*d/c, p = ((n-1)/(n+1))**2;
const phase = 4*Math.PI*n*d/base.wavelength_nm;
const den = 1+p*p-2*p*Math.cos(phase);
const gd = time*(1-p*p)/den;
const gdd = -4*time*time*p*(1-p*p)*Math.sin(phase)/(den*den);
const etalon = delay({...base,layers:[{n,thickness_nm:d}]});
for (const port of [etalon.r,etalon.t]) {
  near(port.gd_fs,gd,1e-8);
  near(port.gdd_fs2,gdd,1e-8);
  check(Math.abs(port.gdd_fs2-gdd) < Math.abs(port.coarse.gdd_fs2-gdd));
  near(port.difference.gdd_fs2,Math.abs(port.gdd_fs2-port.coarse.gdd_fs2),1e-16);
}

// Linear n(lambda) in a fully matched stack has constant group index.
const table = {source:'synthetic',samples:[[500,1.5,0],[700,1.7,0]]};
const stack = {incident_n:table,substrate_n:table,layers:[{n:table,thickness_nm:300}]};
near(delay({...base,...stack}).t.gd_fs,300/c,1e-11);
const knot = {source:'synthetic',samples:[[500,1.5,0],[600,1.6,0],[700,1.9,0]]};
check(delay({...base,substrate_n:knot}).t.status==='material_knot');
const thick = delay({...base,layers:[{n:1,thickness_nm:1200000}]});
check(thick.t.status==='phase_step_too_large' && thick.t.gdd_fs2===null);
for (const invalid of [{relative_step:0},{amplitude_floor:-1},{...stack,wavelength_nm:500}]) {
  let threw = false;
  try { delay({...base,...invalid}); } catch { threw = true; }
  check(threw);
}
