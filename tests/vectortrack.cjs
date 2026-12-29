'use strict';
const vectortrack=require('../os_photonics/vectortrack.cjs');
function check(ok) { if (!ok) throw Error('unexpected tracking result'); }
function near(x,y,t=1e-7) { if (!(Math.abs(x-y)<t)) throw Error(x+' vs '+y); }
const input={spacing_nm:250,count:2,samples:[980,990,1000,1010,1020].map(wavelength_nm=>({
  wavelength_nm,index_grid:Array.from({length:3},()=>Array(4).fill(1.5))}))};
const r=vectortrack(input);

// Uniform TE10 and TE01 have a wavelength-independent transverse
// eigenvalue, hence d(omega n_eff)/d omega=n^2/n_eff.
for (const [j,m] of r.samples[2].modes.entries()) {
  near(r.centers[0].tracks[j].group_index,1.5**2/m.n_eff);
}
const irregular=vectortrack({...input,samples:[987,995,1000,1008,1011].map(wavelength_nm=>
  ({wavelength_nm,index_grid:input.samples[0].index_grid}))});
near(irregular.centers[0].tracks[0].group_index,r.centers[0].tracks[0].group_index);
const tight=vectortrack({...input,max_amplification:100});
check(tight.centers[0].tracks.every(t=>t.status==='ill_conditioned_stencil' && t.group_index===null));
const gap=vectortrack({...input,max_iterations:1});
check(gap.centers[0].tracks.every(t=>t.status==='incomplete_basis' && t.group_index===null));

function sweep(deltas) {
  return {...input,samples:deltas.map((d,k)=>({wavelength_nm:980+10*k,
    index_grid:Array.from({length:4},(_,j)=>Array.from({length:4},(_,i)=>
      Math.abs((d>0?i:j)-1.5)<1 ? 1.5+Math.abs(d) : 1.5))}))};
}
const degenerate=vectortrack(sweep([0,0,0,0,0]));
const c=degenerate.centers[0];
check(c.tracks.every(t=>t.status==='clustered' && t.group_index===null));
near(c.subspace_mean.group_index,r.centers[0].tracks[0].group_index);
check(degenerate.steps.every(s=>s.principal_powers[0]>0.999));
const jump=vectortrack(sweep([0.1,0.1,-0.1,-0.1,-0.1]));
check(jump.centers[0].tracks.every(t=>t.status==='step_sensitive' && t.group_index===null));

// Two smoothly varying regions exchange contrast at 995 nm. In this
// symmetric box the two linear polarizations exchange eigenvalue order.
const crossing={...input,samples:input.samples.map(({wavelength_nm})=>({wavelength_nm,
  index_grid:Array.from({length:4},(_,j)=>Array.from({length:4},(_,i)=>
    1.6+0.003*(wavelength_nm-995)*((Math.abs(i-1.5)<1?1:0)-(Math.abs(j-1.5)<1?1:0))))}))};
const tracked=vectortrack(crossing);
const [a,b]=tracked.centers[0].tracks;
check(a.orders.join()==='1,1,0,0,0' && b.orders.join()==='0,0,1,1,1');
check(a.status==='estimated' && b.status==='estimated');
const orderOnly=tracked.samples[2].modes[0].n_eff-
  50*(tracked.samples[3].modes[0].n_eff-tracked.samples[1].modes[0].n_eff);
check(Math.abs(a.group_index-orderOnly)>0.3);
near((a.group_index+b.group_index)/2,tracked.centers[0].subspace_mean.group_index);
for (const bad of [{count:1},{min_overlap:2},{samples:input.samples.slice().reverse()}]) {
  let failed=false;
  try {vectortrack({...input,...bad});} catch {failed=true;}
  check(failed);
}
