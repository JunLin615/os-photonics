'use strict';

const guidebox=require('./guidebox.cjs');
const {indexAt}=require('./materials.cjs');
const positive=x=>Number.isFinite(x) && x>0;
const mag=z=>Math.hypot(...z);
const delta=([a,b],[c,d])=>Math.atan2(a*d-b*c,a*c+b*d);
const dot=(u,v)=>u.reduce((s,x,i)=>s+x*v[i],0);
const c=299.792458;
const offsets=[-1,-0.5,0,0.5,1,Math.SQRT1_2];

function compare(a,b,pad=0) {
  const x=a.primary,y=b.primary;
  const overlap=dot(x,y.slice(pad,pad+x.length))/Math.sqrt(dot(x,x)*dot(y,y));
  return {overlap:overlap*overlap,sign:Math.sign(overlap)};
}

module.exports=function guidegdd(input) {
  const {index_grid:g,wavelengths_nm,spacing_nm,dz_nm,polarization,
    from,to,trim_steps:trim=[0,0],padding_cells:p=2,relative_step:step=0.001,
    min_overlap=0.95,amplitude_floor=1e-7,phase_limit_rad:limit=Math.PI/2,
    max_check_rad=1e-4}=input;
  const nx=g?.[0]?.length,nz=g?.length;
  const label=s=>typeof s==='string' && new RegExp('^(left|right)_'+polarization+'(0|[1-9][0-9]*)$').test(s);
  if (!['TE','TM'].includes(polarization) || !label(from) || !label(to) ||
      !Array.isArray(wavelengths_nm) || !wavelengths_nm.length || !wavelengths_nm.every(positive) ||
      !Array.isArray(g) || !(nz>=2 && nz<=128 && nx>=3) || !Number.isInteger(p) || p<1 || nx+2*p>40 ||
      !g.every(row=>Array.isArray(row) && row.length===nx) ||
      !Array.isArray(trim) || trim.length!==2 || !trim.every(v=>Number.isInteger(v) && v>=0) ||
      trim[0]+trim[1]>nz-1 || ![spacing_nm,dz_nm,min_overlap,amplitude_floor,step,limit,max_check_rad].every(positive) ||
      step>=0.25 || limit>Math.PI || min_overlap>1)
    throw new RangeError('invalid guide, channel labels, reference planes or frequency checks');
  const Z=label=>label.startsWith('left_') ? trim[0] : trim[1];
  const reference=label=>(label.startsWith('left_')?trim[0]:nz-1-trim[1])*dz_nm;
  function evaluate(wavelength_nm,pad) {
    const index_grid=g.map(row=>{
      const v=row.map(spec=>{
        const [n,k]=indexAt(spec,wavelength_nm);
        if (k!==0) throw new RangeError('require lossless guide materials');
        return n;
      });
      return [...Array(pad).fill(v[0]),...v,...Array(pad).fill(v.at(-1))];
    });
    for (let j=0;j<nz;j++) {
      const edge=j<=trim[0]?0:j>=nz-1-trim[1]?nz-1:null;
      if (edge!==null && index_grid[j].some((x,i)=>x!==index_grid[edge][i]))
        throw new RangeError('trim crosses a nonuniform lead');
    }
    let box;
    try { box=guidebox({index_grid,wavelength_nm,polarization,spacing_nm,dz_nm}); }
    catch (e) {
      if (e instanceof RangeError && /channel threshold|propagating box channels/.test(e.message))
        return {wavelength_nm,status:'cutoff'};
      throw e;
    }
    const i=box.channels.indexOf(from), j=box.channels.indexOf(to);
    if (i<0 || j<0) return {wavelength_nm,status:'missing_channel'};
    const modes=[box.basis[i],box.basis[j]];
    const remove=Z(from)*modes[0].phase_step_rad+Z(to)*modes[1].phase_step_rad;
    const [a,b]=box.S[j][i], x=Math.cos(remove),y=Math.sin(remove);
    const amplitude=[a*x+b*y,b*x-a*y];
    return {wavelength_nm,status:'sampled',modes,amplitude,channels:box.channels,
      nearest_threshold:box.nearest_threshold,unitarity_error:box.unitarity_error};
  }
  function stencil(w,pad) {
    const rows=offsets.map(t=>evaluate(w/(1+t*step),pad));
    const center=rows[2];
    const samples=rows.map(({modes,...r})=>r);
    const reject=status=>({status,gd_fs:null,gdd_fs2:null,samples});
    const failed=rows.find(r=>r.status!=='sampled');
    if (failed) return reject(failed.status);
    // A piecewise-linear n(lambda) kink has no two-sided derivative.
    const kink=g.some(row=>row.some(spec=>Array.isArray(spec?.samples) &&
      spec.samples.some(([v,n],i,list)=>{
        if (!i || i===list.length-1 || v<=w/(1+step) || v>=w/(1-step)) return false;
        const left=(n-list[i-1][1])/(v-list[i-1][0]);
        const right=(list[i+1][1]-n)/(list[i+1][0]-v);
        return Math.abs(left-right)>64*Number.EPSILON*Math.max(1,Math.abs(left),Math.abs(right));
      })));
    if (kink) return reject('material_kink');
    const aligned=rows.map((r,i)=>{
      const pair=r.modes.map((m,j)=>compare(center.modes[j],m));
      samples[i].alignment=pair;
      samples[i].kinds=r.modes.map(m=>m.kind);
      return r.amplitude.map(x=>x*pair[0].sign*pair[1].sign);
    });
    if (rows.some(r=>r.channels.join('/')!==center.channels.join('/') ||
        r.modes.some((m,i)=>m.kind==='near_light_line' || m.kind!==center.modes[i].kind)))
      return reject('mode_set_change');
    if (samples.some(r=>r.alignment.some(a=>a.overlap<min_overlap))) return reject('weak_overlap');
    if (aligned.some(z=>mag(z)<amplitude_floor)) return reject('low_amplitude');
    const phase=aligned.map(z=>delta(aligned[2],z));
    if (phase.some(x=>Math.abs(x)>=limit)) return reject('phase_step');
    const h=2*Math.PI*c*step/w;
    const fine=(phase[3]-phase[1])/h, coarse=(phase[4]-phase[0])/(2*h);
    const fine2=4*(phase[3]+phase[1])/(h*h),coarse2=(phase[4]+phase[0])/(h*h);
    const gd_fs=(4*fine-coarse)/3, gdd_fs2=(4*fine2-coarse2)/3;
    // An independent noncommensurate frequency tests hidden complete turns.
    const check=phase[5]-h*Math.SQRT1_2*gd_fs-h*h*gdd_fs2/4;
    if (![gd_fs,gdd_fs2,check].every(Number.isFinite) || h*0.5<=64*Number.EPSILON*2*Math.PI*c/w)
      return reject('unresolved_frequency');
    const details={samples,phase_check_rad:check,gd_step_delta_fs:fine-coarse,
      gdd_step_delta_fs2:fine2-coarse2,amplitude:aligned[2],kinds:samples[2].kinds};
    if (Math.abs(check)>max_check_rad) return {...reject('phase_model_mismatch'),...details};
    return {status:'estimated',gd_fs,gdd_fs2,...details,profiles:center.modes};
  }
  const centers=wavelengths_nm.map(wavelength_nm=>{
    const base=stencil(wavelength_nm,0), wide=stencil(wavelength_nm,p);
    let comparison={status:'incomplete'};
    if (base.profiles && wide.profiles) {
      const alignment=base.profiles.map((m,i)=>compare(m,wide.profiles[i],p));
      if (alignment.some(a=>a.overlap<min_overlap) || base.kinds.some((k,i)=>k!==wide.kinds[i]))
        comparison={status:'basis_change',alignment};
      else comparison={status:'compared',alignment,gd_delta_fs:wide.gd_fs-base.gd_fs,
        gdd_delta_fs2:wide.gdd_fs2-base.gdd_fs2};
    }
    delete base.profiles;
    delete wide.profiles;
    return {wavelength_nm,base,wide,comparison};
  });
  return {method:'box-channel-phase-derivatives',polarization,from,to,
    reference_planes_nm:[reference(from),reference(to)],trim_steps:trim,padding_cells:p,
    relative_step:step,offsets,min_overlap,amplitude_floor,phase_limit_rad:limit,max_check_rad,centers};
};
