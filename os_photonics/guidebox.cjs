'use strict';

const guide2d=require('./guide2d.cjs');
const multiport=require('./multiport.cjs');
const circuit=require('./circuit.cjs');
const power=([a,b])=>a*a+b*b;

module.exports=function guidebox(input) {
  const {index_grid:g,wavelength_nm,polarization,spacing_nm,dz_nm,
    gap_steps=[],tolerance=1e-9}=input;
  if (!Array.isArray(gap_steps) || !gap_steps.every(v=>Number.isInteger(v) && v>=0 &&
      2*g.length-1+v<=128) || new Set(gap_steps).size!==gap_steps.length)
    throw new RangeError('need distinct nonnegative gaps and at most 128 total rows');
  const spec={index_grid:g,wavelength_nm,polarization,spacing_nm,dz_nm};
  const {basis,evanescent,columns,nearest_threshold}=guide2d.box(spec);
  const source='guide2d complete propagating box';
  const channels=basis.map(b=>b.side+'_'+polarization+b.index);
  const reference_planes_nm=basis.map(b=>b.reference_z_nm);
  const trials=columns.map((outgoing,j)=>({
    incident:basis.map((_,i)=>[Number(i===j),0]),outgoing
  }));
  const {S,unitary,reciprocal,unitarity_error,reciprocity_error,max_power_gain,min_power_gain}=
    multiport({source,channels,trials,wavelength_nm,tolerance});
  const summaries=columns.map((column,j)=>{
    const sum=fn=>column.reduce((s,x,i)=>s+(fn(basis[i]) ? power(x) : 0),0);
    return {channel:channels[j],guided:sum(b=>b.kind==='guided'),
      box_radiation:sum(b=>b.kind==='box_radiation'),
      near_light_line:sum(b=>b.kind==='near_light_line'),balance_error:1-sum(()=>true)};
  });
  if (gap_steps.length && !g[0].every((v,i)=>v===g.at(-1)[i]))
    throw new RangeError('identical end leads required for a repeated pair');
  const decay=Math.max(0,...evanescent.map(b=>b.decay_per_step));
  const pairs=gap_steps.map(gap=>{
    // Two identical segments. At gap zero the end centers coincide.
    const rows=[...g,...Array(gap).fill(g[0]),...g.slice(1)];
    const joined=guide2d.box({...spec,index_grid:rows});
    const full_S=basis.map((_,i)=>joined.columns.map(row=>row[i]));
    const component=(prefix,shift)=>({source,S,channels:channels.map(c=>prefix+c),
      reference_planes_nm:reference_planes_nm.map(z=>z+shift)});
    const links=basis.filter(b=>b.side==='right').map(b=>{
      const phase=gap*b.phase_step_rad;
      const suffix='_'+polarization+b.index;
      return {source:'uniform discrete box lead',channels:['a_right'+suffix,'b_left'+suffix],
        through:[Math.cos(phase),Math.sin(phase)]};
    });
    const chain=circuit({wavelength_nm,links,tolerance,components:[
      component('a_',0),component('b_',(g.length-1+gap)*dz_nm)]});
    const info={gap_steps:gap,status:chain.status,full_S,condition_inf:chain.condition_inf,
      slowest_decay:evanescent.length ? decay**gap : null};
    if (!chain.S) return {...info,cascade_S:null,complex_errors:null,
      max_complex_error:null,max_power_error:null};
    let max_power_error=0;
    const complex_errors=full_S.map((row,i)=>row.map((z,j)=>{
      const v=chain.S[i][j];
      max_power_error=Math.max(max_power_error,Math.abs(power(z)-power(v)));
      return Math.hypot(z[0]-v[0],z[1]-v[1]);
    }));
    return {...info,cascade_S:chain.S,complex_errors,
      max_complex_error:Math.max(...complex_errors.flat()),max_power_error};
  });
  return {method:'complete-box-port-scattering',wavelength_nm,polarization,spacing_nm,dz_nm,
    source,channels,reference_planes_nm,S,basis,evanescent,nearest_threshold,
    summaries,unitary,reciprocal,unitarity_error,reciprocity_error,max_power_gain,min_power_gain,
    tolerance,pairs};
};
