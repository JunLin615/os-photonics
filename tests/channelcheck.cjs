'use strict';
const channelcheck=require('../os_photonics/channelcheck.cjs');
const channel=require('../os_photonics/channel.cjs');
function check(ok) { if (!ok) throw Error('unexpected channelcheck result'); }
function near(x,y,tol=1e-11) { if (!(Math.abs(x-y)<tol)) throw Error(x+' vs '+y); }
const index_grid=Array.from({length:15},(_,j) =>
  Array.from({length:15},(_,i) => Math.hypot(i-7,j-7)<4 ? 1.47 : 1.45));
const input={wavelength_nm:1000,n_clad:1.45,spacing_nm:500,index_grid,padding_cells:3};
const r=channelcheck(input);

check(r.mesh.nx===31 && r.window.nx===21);
near(r.mesh.wall_span_nm[0],r.baseline.wall_span_nm[0]);
near(r.window.wall_span_nm[1]-r.baseline.wall_span_nm[1],3000);
for (const run of [r.baseline,r.window,r.mesh]) near(run.modes[0].power,1);
near(r.baseline.modes[0].shared_power,1);
check(r.window.modes[0].shared_power<1 && r.mesh.modes[0].shared_power<1);
check(r.mesh_comparison.matches[0].mapped_power<1);

// Independent direct sum over the common 15 x 15 nodes.
const big=Array.from({length:21},(_,j) => Array.from({length:21},(_,i) =>
  Math.hypot(i-10,j-10)<4 ? 1.47 : 1.45));
const c=channel(input).modes[0], d=channel({...input,index_grid:big}).modes[0];
let power=0, amplitude=0;
for (let j=0;j<15;++j) for (let i=0;i<15;++i) {
  const x=d.field_m_inv[j+3][i+3];
  power+=x*x;
  amplitude+=x*c.field_m_inv[j][i];
}
near(r.window.modes[0].shared_power,power*(500e-9)**2);
near(r.window_comparison.matches[0].best_overlap,(amplitude*(500e-9)**2)**2);

// Parabolic permittivity profile with independently sampled nested data.
// The first excited pair can rotate, so check the whole subspace.
const n=1.45,peak=1.47,radius=5600,h=800;
const profile=(size,pitch) => Array.from({length:size},(_,j) =>
  Array.from({length:size},(_,i) => {
    const r=pitch*Math.hypot(i-(size-1)/2,j-(size-1)/2);
    return r>=radius ? n : Math.sqrt(peak**2-(peak**2-n**2)*(r/radius)**2);
  }));
const graded={wavelength_nm:1000,n_clad:n,spacing_nm:h,index_grid:profile(17,h),
  refined_grid:profile(35,h/2),count:3};
const a=channelcheck(graded);
const exact=peak**2-2*Math.sqrt(peak**2-n**2)*1000/(2*Math.PI*radius);
check(a.refinement==='supplied_nested');
const error=run=>Math.abs(run.modes[0].n_eff**2-exact);
check(error(a.mesh)<error(a.baseline)/3 && error(a.mesh)<5e-5);
check(a.warnings.some(w => w.code==='clustered_orders'));
for (const m of a.mesh_comparison.matches.slice(1)) {
  check(m.projection_power>0.999 && m.projection_power<=1+1e-11);
  if (m.order!==m.best_order)
    check(a.warnings.some(w=>w.run==='mesh' && w.code==='order_exchange' && w.order===m.order));
}

const small={...input,spacing_nm:1000,cutoff_margin_n2:0.001,
  index_grid:Array.from({length:5},(_,j)=>Array.from({length:5},(_,i)=>
    i===2 && j===2 ? 1.47 : 1.45))};
const cutoff=channelcheck(small);
for (const code of ['near_cutoff','no_match','cutoff_sensitive','status_change'])
  check(cutoff.warnings.some(w=>w.code===code));
check(cutoff.mesh_comparison.matches[0].best_order===null);
const failed=channelcheck({...small,max_iterations:1});
check(!failed.baseline.modes.length && failed.warnings.some(w=>w.code==='unconverged'));
for (const invalid of [{padding_cells:0},{min_overlap:1.1},{refined_grid:[[1]]},
    {refined_grid:profile(31,250)}]) {
  let rejected=false;
  try { channelcheck({...input,...invalid}); } catch { rejected=true; }
  check(rejected);
}
