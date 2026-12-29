'use strict';
const fiberbounds=require('../os_photonics/fiberbounds.cjs');
const fiberbeat=require('../os_photonics/fiberbeat.cjs');
const p={wavelength_nm:1550,radius_nm:500,n_core:1.8,n_clad:1,source:'synthetic',
  mode_power_W:{HE11_x:1,TM01:1},length_nm:1000,
  sector:{radius_nm:500,center_rad:0,span_rad:Math.PI},
  coherence_caps:[{modes:['HE11_x','TM01'],max_abs:0.5}]};
const check=ok=>{if (!ok) throw Error('unexpected fiber bounds');};
const near=(x,y,t=1e-8)=>{if (!(Math.abs(x-y)<t)) throw Error(x+' vs '+y);};
const r=fiberbounds(p);
const beam={...p,forward:{HE11_x:[1,0],TM01:[1,0]},lengths_nm:[0]};
const ref=fiberbeat(beam),L=ref.pairs[2].beat_length_nm;
const width=ref.samples[0].sector_net_W-r.incoherent_W;
near(r.interval_W[0],r.incoherent_W-width/2);
near(r.interval_W[1],r.incoherent_W+width/2);
check(width>0.3);
const averaged=fiberbounds({...p,length_nm:L,half_range_nm:L/2});
near(averaged.interval_W[1]-averaged.interval_W[0],0);
const zero=fiberbounds({...p,coherence_caps:[{modes:['TM01','HE11_x'],max_abs:0}]});
near(zero.interval_W[0],r.incoherent_W);
near(zero.interval_W[1],r.incoherent_W);

// Four equal-power modes on a 45-degree half disk. Let x,y be the
// unit HE vectors, t,m the TE and TM vectors. The cross power is
// A (y-x).t + B (x+y).m. Since |y-x|^2+|x+y|^2=4, its exact maximum
// is 2 hypot(A,B), attained by taking t,m along orthogonal axes.
const four={...p,mode_power_W:{HE11_x:1,HE11_y:1,TE01:1,TM01:1},
  sector:{...p.sector,center_rad:Math.PI/4},coherence_caps:[]};
const result=fiberbounds(four),g=fiberbeat({...beam,sector:four.sector}).gram;
const W=2*Math.hypot(g[1][2]+g[2][1],g[0][3]+g[3][0]);
check(result.independent_pair_interval_W[1]-result.interval_W[1]>0.3);
function replay(input,extreme) {
  const a=extreme.launch_ensemble;
  let sum=0;
  for (const forward of a) {
    const {samples}=fiberbeat({...input,forward,lengths_nm:[input.length_nm]});
    sum+=samples[0].mean_sector_net_W/a.length;
  }
  near(sum,extreme.feasible_W);
  for (const [name,P] of Object.entries(input.mode_power_W)) {
    near(a.reduce((s,f)=>s+Math.hypot(...f[name])**2/a.length,0),P);
  }
  for (const {modes:[i,j],max_abs} of input.coherence_caps) {
    let x=0,y=0;
    for (const f of a) {
      x+=f[i][0]*f[j][0]+f[i][1]*f[j][1];
      y+=f[i][1]*f[j][0]-f[i][0]*f[j][1];
    }
    check(Math.hypot(x,y)/a.length<=max_abs*Math.sqrt(input.mode_power_W[i]*input.mode_power_W[j])+1e-9);
  }
}
for (const sign of [-1,1]) {
  const extreme=sign===1?result.maximum:result.minimum;
  const exact=result.incoherent_W+sign*W;
  check(sign*(exact-extreme.feasible_W)>=-1e-10);
  check(sign*(exact-extreme.feasible_W)<=extreme.gap_W+1e-10&&extreme.gap_W<1e-6);
  replay(four,extreme);
}
const partial={...four,half_range_nm:225,mode_power_W:{HE11_x:0.2,HE11_y:0.8,TE01:2,TM01:1},
  coherence_caps:[...p.coherence_caps,{modes:['TE01','TM01'],max_abs:0}]};
const b=fiberbounds(partial);
replay(partial,b.maximum);
check(b.maximum.gap_W<1e-5);
for (const bad of [{mode_power_W:{HE11_x:-1}},{radius_nm:350},
    {coherence_caps:[...p.coherence_caps,...p.coherence_caps]},
    {coherence_caps:[{modes:['TE01','TM01'],max_abs:0.5}]},
    {coherence_caps:[{modes:['HE11_x','TM01'],max_abs:1.1}]}]) {
  let failed=false;
  try {fiberbounds({...p,...bad});} catch {failed=true;}
  check(failed);
}
