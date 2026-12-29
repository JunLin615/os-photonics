'use strict';
const rectbound=require('./rectbound.cjs');
const sq=([x,y])=>x*x+y*y;
const dot=(a,b)=>a.reduce((s,q,i)=>s+q.Hx*b[i].Hx+q.Hy*b[i].Hy,0);
const phasor=([x,y],p)=>[x*Math.cos(p)-y*Math.sin(p),x*Math.sin(p)+y*Math.cos(p)];
const ratio=(a,b)=>Math.abs(dot(a,b))/Math.sqrt(dot(a,a)*dot(b,b));
const valid=r=>r.status==='bound_witness';
const time=L=>L*1e6/299792458; // fs per unit group index, L in nm

function channel(input,polarization,step) {
  const p={...input,polarization};
  const {fine,base,shifted,slab_upper_n_eff,box}=rectbound(p);
  const {H_series_A_m:ref,...mode}=fine;
  const info={polarization,mode,base,shifted,slab_upper_n_eff,box};
  if (!valid(mode)) return {...info,status:'no_resolved_port'};
  function slope(h) {
    const sample=x=>rectbound.trial({...p,wavelength_nm:p.wavelength_nm/x},
      mode.degree,mode.scale_nm);
    const a=sample(1-h),b=sample(1+h);
    if (!valid(a) || !valid(b)) return null;
    const overlap=Math.min(ratio(ref,a.H_series_A_m),ratio(ref,b.H_series_A_m));
    return {group_index:((1+h)*b.n_eff-(1-h)*a.n_eff)/(2*h),overlap};
  }
  const coarse=slope(step),fineStep=slope(step/2);
  const phase_rad=2*Math.PI*input.length_nm*mode.n_eff/input.wavelength_nm;
  const info2={...info,phase_rad,coarse,fineStep};
  if (!coarse || !fineStep || Math.min(coarse.overlap,fineStep.overlap)<0.99 ||
      !(coarse.group_index>0 && fineStep.group_index>0))
    return {...info2,status:'untracked_slope'};
  const group_index=fineStep.group_index;
  return {...info2,status:'tracked',group_index,
    step_delta:group_index-coarse.group_index,
    slope_minus_energy:group_index-mode.energy_group_index,
    delay_fs:time(input.length_nm)*group_index};
}

module.exports=function rectphase(input) {
  const {length_nm:L,frequency_step:h=0.002,incident_sqrt_W:a,wavelength_nm}=input;
  if (!Number.isFinite(L) || L<0 || !Number.isFinite(h) || h<1e-5 || h>0.02 ||
      !Array.isArray(a) || a.length!==2 || !a.every(z=>Array.isArray(z)&&z.length===2&&z.every(Number.isFinite)) ||
      !Number.isFinite(sq(a[0])+sq(a[1])) || !(sq(a[0])+sq(a[1])>0))
    throw new RangeError('need nonnegative nm length, relative step 1e-5..0.02 and two finite nonzero-total power waves');
  const Ex=channel(input,'Ex',h),Ey=channel(input,'Ey',h);
  const info={method:'open-rectangular-modal-phase',wavelength_nm,length_nm:L,
    n_core:input.n_core,n_clad:input.n_clad,core_nm:input.core_nm,frequency_step:h,
    incident_sqrt_W:a,Ex,Ey};
  if (![Ex,Ey].every(c=>valid(c.mode))) return {...info,status:'no_resolved_pair'};
  if (Math.max(Ex.phase_rad,Ey.phase_rad)>1e10)
    throw new RangeError('unresolved carrier phase');
  const kL=2*Math.PI*L/wavelength_nm;
  const delta_n_eff=Ex.mode.n_eff-Ey.mode.n_eff;
  const phase_difference_rad=kL*delta_n_eff;
  const output=[phasor(a[0],Ex.phase_rad),phasor(a[1],Ey.phase_rad)];
  const analyzer=s=>sq(output[0].map((x,i)=>x+s*output[1][i]))/2;
  const plus_W=analyzer(1),minus_W=analyzer(-1);
  const input_W=sq(a[0])+sq(a[1]);
  if (!Number.isFinite(plus_W+minus_W)) throw new RangeError('unresolved power');
  function comparison(key) {
    const x=Ex[key],y=Ey[key];
    if (!valid(x) || !valid(y)) return null;
    const change=phase_difference_rad-kL*(x.n_eff-y.n_eff);
    return {delta_phase_rad:change,
      delta_energy_delay_fs:time(L)*(Ex.mode.energy_group_index-Ey.mode.energy_group_index-
        (x.energy_group_index-y.energy_group_index))};
  }
  const basis=comparison('base'),scale=comparison('shifted');
  const tracked=Ex.status==='tracked' && Ey.status==='tracked';
  const separation=Math.abs(delta_n_eff);
  const uncertainty=Math.max(...['base','shifted'].map(key=>{
    const x=Ex[key],y=Ey[key];
    return valid(x)&&valid(y)?Math.abs(delta_n_eff-(x.n_eff-y.n_eff)):Infinity;
  }));
  return {...info,status:tracked?'tracked':'untracked_slope',delta_n_eff,phase_difference_rad,
    beat_length_nm:separation>Math.max(1e-10,uncertainty)?wavelength_nm/separation:null,
    differential_delay_fs:tracked?Ex.delay_fs-Ey.delay_fs:null,
    energy_differential_delay_fs:time(L)*(Ex.mode.energy_group_index-Ey.mode.energy_group_index),
    basis,scale,input_W,output_sqrt_W:output,plus_W,minus_W,
    balance_error_W:input_W-plus_W-minus_W};
};
