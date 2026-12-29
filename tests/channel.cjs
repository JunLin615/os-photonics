'use strict';

const channel = require('../os_photonics/channel.cjs');
function check(ok) {
  if (!ok) throw Error('unexpected mode or diagnostic');
}
function near(x,y,tol) {
  if (!(Math.abs(x-y)<tol)) throw Error(x+' differs from '+y);
}

const peak = 1.47, n_clad = 1.45, radius = 8500, wavelength_nm = 1000;
const contrast = peak**2 - n_clad**2;
function graded(size,spacing_nm,count=1) {
  const center = (size-1)/2;
  const index_grid = Array.from({length:size},(_,j) =>
    Array.from({length:size},(_,i) => {
      const r = spacing_nm*Math.hypot(i-center,j-center);
      return r >= radius ? n_clad : Math.sqrt(peak**2 - contrast*(r/radius)**2);
    }));
  return channel({index_grid,n_clad,spacing_nm,wavelength_nm,count});
}

// Infinite parabolic n² profile separates into two harmonic oscillators.
// Its low orders decay before the finite profile is clipped to cladding.
const coarse = graded(25,750,3).modes;
const fine = graded(49,375).modes[0];
const wide = graded(33,750).modes[0];
const separation = 2*Math.sqrt(contrast)*wavelength_nm/(2*Math.PI*radius);
const exact = peak**2 - separation;
const error = m => Math.abs(m.n_eff**2-exact);
check(error(fine) < error(coarse[0])/3 && error(fine) < 2e-5);
near(wide.n_eff,coarse[0].n_eff,1e-8);
check(wide.edge_fraction < coarse[0].edge_fraction/100);
near(coarse[1].n_eff**2,exact-separation,2e-4);
near(coarse[1].n_eff,coarse[2].n_eff,1e-10);

for (let j=0;j<3;j++) {
  for (let i=0;i<=j;i++) {
    const a = coarse[i].field_m_inv.flat(), b = coarse[j].field_m_inv.flat();
    const overlap = a.reduce((s,x,k) => s+x*b[k],0)*(750e-9)**2;
    near(overlap,i === j ? 1 : 0,1e-12);
  }
}

const tiny = {n_clad, wavelength_nm, spacing_nm:200,
  index_grid:[[1.45,1.45,1.45,1.45],[1.45,1.47,1.47,1.45],[1.45,1.45,1.45,1.45]]};
check(channel(tiny).diagnostics[0].status === 'below_cladding');
check(channel({...tiny,max_iterations:1}).diagnostics[0].status === 'unconverged');
for (const options of [{n_clad:1.4},{count:9},{spacing_nm:0},
  {index_grid:tiny.index_grid.map(row => row.map(n => n === 1.47 ? 2 : n))}]) {
  let failed = false;
  try { channel({...tiny,...options}); } catch(e) { failed = e instanceof RangeError; }
  check(failed);
}
