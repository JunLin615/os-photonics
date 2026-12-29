'use strict';

const film=require('./film.cjs');
const positive=x=>Number.isFinite(x)&&x>0;
const named=x=>typeof x==='string'&&x.trim();
const validReference=x=>x==='ray'||x==='tangential';

function wrap(x,start) {
  const v=(x-start)%360;
  const value=start+(v<0?v+360:v);
  return value>=start+360?start:value;
}

function predict(stack,row,reference,floor,start) {
  const {wavelength_nm,angle_deg}=row;
  if (stack.substrate_thickness_nm!==undefined)
    return platePrediction(stack,row,reference,floor,start)
  if (['back_layers','exit_n','coherence','alpha_power_m_inv'].some(k=>stack[k]!==undefined)
    ||row.coherence!==undefined) throw Error('Specify a finite substrate for rear data')
  const solve=polarization=>film({...stack,wavelength_nm,angle_deg,polarization}).r;
  const rs=solve('s');
  const rp=solve('p').map(x=>reference==='ray'?-x:x);
  const p=Math.hypot(...rp), s=Math.hypot(...rs);
  const weakP=p<=floor, weakS=s<=floor;
  const status=weakP&&weakS?'both_weak':weakP?'p_weak':weakS?'s_weak':'resolved';
  // Complex division through the normalized s phasor avoids squaring
  // a small denominator. Only the denominator has to be resolved for rho.
  let rho=null;
  if (!weakS) {
    const a=rs[0]/s,b=rs[1]/s;
    rho=[(rp[0]*a+rp[1]*b)/s,(rp[1]*a-rp[0]*b)/s];
    if (!rho.every(Number.isFinite)) throw Error('unresolved amplitude ratio');
  }
  const psi_deg=weakP&&weakS?null:Math.atan2(p,s)*180/Math.PI;
  const delta_deg=weakP||weakS?null:wrap(Math.atan2(rho[1],rho[0])*180/Math.PI,start);
  return {wavelength_nm,angle_deg,rp,rs,rho,psi_deg,delta_deg,status};
}

// The two polarizations see the same random plate phase. Average
// the cross product, not the separate complex reflection coefficients.
function platePrediction(stack,row,reference,floor,start) {
  const {wavelength_nm,angle_deg,coherence=stack.coherence}=row
  const reflection=require('./backside.cjs').reflection
  const get=polarization=>reflection({...stack,wavelength_nm,angle_deg,coherence,polarization})
  const P=get('p'), S=get('s'), sign=reference==='ray'?-1:1
  const mul=([a,b],[x,y])=>[a*x-b*y,b*x+a*y]
  const conj=([x,y])=>[x,-y]
  const cross=(p,s)=>mul(p,conj(s))
  const sub=([x,y],[a,b])=>[x-a,y-b]
  const div=(a,b)=>mul(a,conj(b)).map(x=>x/(b[0]*b[0]+b[1]*b[1]))
  let C=cross(P.reflectedMean,S.reflectedMean)
  if (coherence<1) {
    const h=sub([1,0],cross(P.g,S.g))
    const D=mul(h,cross(P.denominator,S.denominator))
    const z=div(cross(P.coefficient,S.coefficient),D)
    C=C.map((v,i)=>v+(1-coherence)*(1+coherence)*z[i])
  }
  C=C.map(v=>v*sign)
  const p=Math.sqrt(P.R),s=Math.sqrt(S.R)
  const u=p<=floor,v=s<=floor,weak=Math.hypot(...C)<=floor*Math.max(p,s)
  const status=u&&v?'both_weak':u?'p_weak':v?'s_weak':weak?'cross_weak':'resolved'
  const psi_deg=u&&v?null:Math.atan2(p,s)*180/Math.PI
  const delta_deg=status==='resolved'?wrap(Math.atan2(C[1],C[0])*180/Math.PI,start):null
  const degree=u||v?null:Math.hypot(...C)/(p*s)
  if (!(degree===null||degree<=1+1e-8)) throw Error('Invalid plate coherency')
  const coherent=coherence===1
  if (!coherent&&row.observation&&row.observable!=='coherency')
    throw Error('Declare observable=coherency for partially coherent plate observations')
  return {wavelength_nm,angle_deg,coherence,status,psi_deg,delta_deg,
    Rp:P.R,Rs:S.R,cross_ps:C,degree,
    rp:coherent?P.reflectedMean.map(x=>x*sign):null,rs:coherent?S.reflectedMean:null,
    rho:coherent&&!v?C.map(x=>x/S.R):null}
}

function checkSamples(samples) {
  if (!Array.isArray(samples)||!samples.length) throw Error('expected nonempty samples');
  const ids=new Set();
  for (const {wavelength_nm,angle_deg,observation:o} of samples) {
    if (!positive(wavelength_nm)||!Number.isFinite(angle_deg)||Math.abs(angle_deg)>=90)
      throw Error('invalid wavelength or angle');
    if (o===undefined) continue;
    if (![o.id,o.instrument,o.source,o.specimen].every(named)||ids.has(o.id)||
        !['fit','holdout'].includes(o.split)||!['measured','synthetic'].includes(o.kind)||
        !validReference(o.reference)) throw Error('expected distinct observations with provenance and reference');
    ids.add(o.id);
    const psi=o.psi_deg!=null, delta=o.delta_deg!=null;
    if ((!psi&&!delta)||(psi&&(!Number.isFinite(o.psi_deg)||o.psi_deg<0||o.psi_deg>90||
          !positive(o.sigma_psi_deg)))||
        (delta&&(!Number.isFinite(o.delta_deg)||!positive(o.sigma_delta_deg))))
      throw Error('expected Psi or Delta with positive uncertainty in degrees');
  }
}

function scoreModel(stack,samples,settings) {
  const {reference,amplitude_floor,branch_start_deg,unwrap,huber_z}=settings;
  const residuals=[];
  let last=null;
  const predictions=samples.map(row=>{
    const p=predict(stack,row,reference,amplitude_floor,branch_start_deg);
    if (unwrap) {
      last=(p.delta_deg===null||last===null)?p.delta_deg:last+wrap(p.delta_deg-last,-180);
      p.delta_unwrapped_deg=last;
    }
    const o=row.observation;
    if (!o) return p;
    for (const key of ['psi_deg','delta_deg']) {
      if (o[key]==null) continue;
      const circular=key==='delta_deg';
      const observed=circular?wrap(o[key]+(o.reference===reference?0:180),branch_start_deg):o[key];
      const diff=p[key]===null?null:(circular?wrap(p[key]-observed,-180):p[key]-observed);
      const z=diff===null?null:diff/o['sigma_'+key];
      if (z!==null&&!Number.isFinite(z)) throw Error('unresolved standardized residual');
      residuals.push({id:o.id,split:o.split,quantity:key,observed_deg:observed,
        predicted_deg:p[key],residual_deg:diff,z});
    }
    return p;
  });
  function score(split) {
    const rows=residuals.filter(r=>r.split===split);
    if (!rows.length||rows.some(r=>r.z===null)) return null;
    const result=rows.reduce((sum,r)=>{
      const a=Math.abs(r.z);
      return sum+(huber_z!==null&&a>huber_z?huber_z*(2*a-huber_z):a*a);
    },0);
    if (!Number.isFinite(result)) throw Error('score overflow');
    return result;
  }
  return {samples:predictions,residuals,fit_score:score('fit'),holdout_score:score('holdout')};
}

module.exports=function ellipsometry({stack,candidates,samples,reference,
    delta_score,amplitude_floor=1e-14,branch_start_deg=-180,unwrap=false,huber_z=null}) {
  if (!validReference(reference)) throw Error('specify ray or tangential reference');
  if (!Number.isFinite(amplitude_floor)||amplitude_floor<0||
      ![-180,0].includes(branch_start_deg)||typeof unwrap!=='boolean'||
      !(huber_z===null||positive(huber_z))) throw Error('invalid phase or scoring settings');
  if ((stack===undefined)===(candidates===undefined)) throw Error('choose stack or candidates');
  checkSamples(samples);
  const settings={reference,amplitude_floor,branch_start_deg,unwrap,huber_z};
  if (stack!==undefined) return {...settings,...scoreModel(stack,samples,settings)};
  if (!Array.isArray(candidates)||!candidates.length||!Number.isFinite(delta_score)||delta_score<0||
      !samples.some(s=>s.observation?.split==='fit'))
    throw Error('expected candidate stacks, fit observations and nonnegative delta_score');
  const scores=candidates.map((stack,index)=>({index,...scoreModel(stack,samples,settings)}));
  // Never reward missing phases by silently dropping data. A null fit
  // score excludes the candidate while preserving its predictions.
  const ranked=scores.filter(s=>s.fit_score!==null).sort((a,b)=>a.fit_score-b.fit_score);
  const retained=ranked.filter(s=>s.fit_score<=ranked[0].fit_score+delta_score).map(s=>s.index);
  return {...settings,scores,retained,best_index:ranked[0]?.index??null};
};
