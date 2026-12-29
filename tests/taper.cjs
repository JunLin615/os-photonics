'use strict';

const taper = require('../os_photonics/taper.cjs');
const channel = require('../os_photonics/channel.cjs');
function near(x,y,tol=1e-11) {
  if (!Number.isFinite(x) || Math.abs(x-y)>tol) throw Error(x+' differs from '+y);
}
function check(ok) {
  if (!ok) throw Error('unexpected taper diagnostic');
}
const core = offset => Array.from({length:15},(_,j) =>
  Array.from({length:15},(_,i) => Math.hypot(i-7-offset,j-7)<4 ? 1.47 : 1.45));
const start = {z_nm:0,index_grid:core(0)};
const end = {z_nm:50000,index_grid:core(1)};
const base = {wavelength_nm:1000,n_clad:1.45,spacing_nm:500,
  incident:[[3,0],[0,4],[0,0]],slices:[start,end]};
const uniform = taper({...base,slices:[start,{...start,z_nm:12000},{...start,z_nm:50000}],refine:true});
near(uniform.retained_fraction,1);
near(uniform.discarded_fraction,0);
near(uniform.longitudinal_delta.relative_field_norm,0);
uniform.outgoing.forEach(([a,b],i) => {
  const phi = uniform.planes[0].modes[i].beta_rad_m*50e-6;
  const [r,q] = base.incident[i];
  near(a,r*Math.cos(phi)-q*Math.sin(phi));
  near(b,r*Math.sin(phi)+q*Math.cos(phi));
});

// Independent real-space synthesis and analysis for an offset core.
const moved = taper(base);
const solve = slice => channel({...base,...slice,count:3}).modes;
const left = solve(start), right = solve(end);
const input = left.map((m,i) => {
  const [r,q] = base.incident[i];
  const p = m.beta_rad_m*25e-6;
  return [r*Math.cos(p)-q*Math.sin(p),r*Math.sin(p)+q*Math.cos(p)];
});
right.forEach((mode,j) => {
  const [a,b] = [0,1].map(k => {
    let sum = 0;
    mode.field_m_inv.forEach((row,y) => row.forEach((v,x) => {
      const field = left.reduce((s,m,i) => s+input[i][k]*m.field_m_inv[y][x],0);
      sum += field*v*(500e-9)**2;
    }));
    return sum;
  });
  const p = mode.beta_rad_m*25e-6;
  near(moved.outgoing[j][0],a*Math.cos(p)-b*Math.sin(p));
  near(moved.outgoing[j][1],a*Math.sin(p)+b*Math.cos(p));
});
near(moved.retained_fraction+moved.discarded_fraction,1);
check(moved.discarded_fraction>0);
const one = taper({...base,incident:[[1,0]],refine:true});
near(one.segments[0].omitted_by_input[0],one.discarded_fraction);
check(one.longitudinal_delta.relative_field_norm>0);
check(taper({...base,max_iterations:1}).retained_fraction===null);
for (const options of [{reflections:true},{incident:[[0,0]]},{slices:[end,start]},
  {slices:[start,{...end,index_grid:core(1).slice(1)}]}]) {
  let failed = false;
  try { taper({...base,...options}); } catch(e) { failed = e instanceof RangeError; }
  check(failed);
}
