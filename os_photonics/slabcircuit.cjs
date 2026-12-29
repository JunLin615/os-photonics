'use strict';

const slabopen=require('./slabopen.cjs');
const circuit=require('./circuit.cjs');
const {indexAt}=require('./materials.cjs');
const power=([a,b])=>a*a+b*b;
const delta=([x,y],[a,b])=>[x-a,y-b];

function difference(a,b) {
  const dr=delta(a.r,b.r),dt=delta(a.t,b.t);
  return {dr,dt,r_error:Math.hypot(...dr),t_error:Math.hypot(...dt),
    R_delta:a.R-b.R,T_delta:a.T-b.T,radiation_delta:a.radiation-b.radiation};
}

// Identical leads and a mirror-symmetric scatterer fix both columns.
// The even/odd coherent drives diagonalize S and its power deficit.
function component(single,run,channels,origin) {
  const {r,t}=run;
  const even_gain=(r[0]+t[0])**2+(r[1]+t[1])**2;
  const odd_gain=power(delta(r,t));
  return {wavelength_nm:single.wavelength_nm,channels,reference_planes_nm:[origin,origin+single.length_nm],
    source:'slabopen symmetric TE fundamental',kind:'calculated',S:[[r,t],[t,r]],
    materials:{n_core:single.n_core,n_clad:single.n_clad,n_defect:single.n_defect},
    guided_phase_rad_nm:run.phase_step_rad/run.dz_nm,
    radiation_single:run.radiation,radiation_even:1-even_gain,radiation_odd:1-odd_gain,
    max_power_gain:Math.max(even_gain,odd_gain),quadrature_change:run.quadrature_change,
    closure_error:run.closure_error,balance_error:run.balance_error};
}

function comparePair(single,level,gap) {
  const run=level===1?single.base:single.mesh;
  const length=single.length_nm, distance=gap*single.base.dz_nm;
  const angle=gap*level*run.phase_step_rad;
  const components=[component(single,run,['L','a'],0),
    component(single,run,['b','R'],length+distance)];
  const links=[{source:'uniform slab TE0',channels:['a','b'],through:[Math.cos(angle),Math.sin(angle)]}];
  const chain=circuit({wavelength_nm:single.wavelength_nm,components,links});
  const full=slabopen.pair(single,level,gap,false);
  const propagating=slabopen.pair(single,level,gap,true);
  const resolved=chain.status==='solved' && full.status==='resolved' && propagating.status==='resolved';
  const guided=chain.S ? {r:chain.S[0][0],t:chain.S[1][0],R:power(chain.S[0][0]),
    T:power(chain.S[1][0]),radiation:chain.component_deficits_W_m.reduce((a,b)=>a+b,0),
    S:chain.S,condition_inf:chain.condition_inf,inverse_gain_inf:chain.inverse_gain_inf,
    balance_error:chain.balance_error_W_m} : null;
  return {status:resolved?'resolved':'unresolved',guided,propagating,full,
    total:resolved?difference(full,guided):null,
    radiation_feedback:resolved?difference(propagating,guided):null,
    evanescent_feedback:resolved?difference(full,propagating):null};
}

module.exports=function slabcircuit(input) {
  const {channels=['L_TE0','R_TE0'],gap_cells:gap,wavelength_nm}=input;
  if (!Array.isArray(channels) || channels.length!==2 ||
      !channels.every(x=>typeof x==='string' && x.trim()) || channels[0]===channels[1] ||
      (gap!==undefined && (!Number.isInteger(gap) || gap<0 || gap>64)))
    throw new RangeError('need distinct channel labels and optional integer gap_cells in [0,64]');
  const spec={...input};
  for (const key of ['n_core','n_clad','n_defect']) {
    const [n,k]=indexAt(input[key],wavelength_nm);
    if (k!==0) throw new RangeError('only lossless slab materials supported');
    spec[key]=n;
  }
  const single=slabopen(spec);
  const info={method:'open-slab-guided-circuit',single};
  if (single.status!=='resolved') return {...info,status:'unresolved',component:null};
  const main=component(single,single.mesh,channels,0);
  if (main.max_power_gain>1+single.tolerance)
    return {...info,status:'unresolved_passivity',component:null};
  const result={...info,status:'resolved',component:{...main,material_inputs:{n_core:input.n_core,n_clad:input.n_clad,n_defect:input.n_defect},
    mesh_change:single.comparison}};
  if (gap!==undefined) {
    const base=comparePair(single,1,gap),mesh=comparePair(single,2,gap);
    const resolved=base.status==='resolved' && mesh.status==='resolved';
    result.pair={gap_cells:gap,gap_nm:gap*single.base.dz_nm,
      reference_planes_nm:[0,2*single.length_nm+gap*single.base.dz_nm],
      status:resolved?'resolved':'unresolved',base,mesh,
      mesh_change:resolved?difference(mesh.full,base.full):null,
      feedback_mesh_change:resolved?{
        radiation_T:mesh.radiation_feedback.T_delta-base.radiation_feedback.T_delta,
        evanescent_T:mesh.evanescent_feedback.T_delta-base.evanescent_feedback.T_delta}:null};
  }
  return result;
};
