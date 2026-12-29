'use strict';
const fiberbeat=require('./fiberbeat.cjs');
const {indexAt}=require('./materials.cjs');
const c=299792.458; // nm/ps
const tau=2*Math.PI,j=2.404825557695773;
const positive=x=>Number.isFinite(x)&&x>0;

// Within one linear dispersion interval n/lambda is affine in frequency.
// Find the exact range of V^2, a quadratic, including its stationary point.
function coverage(spec,lo,hi) {
  function ends(material) {
    if (material?.model||material?.samples?.some(([x])=>x>lo&&x<hi))
      throw new RangeError('require a single linear material segment or real constant across the spectrum');
    return [lo,hi].map(w=>{
      const [n,k]=indexAt(material,w);
      if (k!==0) throw new RangeError('need lossless materials');
      return n/w;
    });
  }
  const [n,m]=ends(spec.n_core),[p,q]=ends(spec.n_clad);
  if (!(n>p&&m>q)) throw new RangeError('core contrast crosses zero');
  const D=n-p,S=n+p,d=(m-q)-D,s=(m+q)-S;
  const values=[0,1];
  if (d*s!==0) {
    const t=-(D*s+S*d)/(2*d*s);
    if (t>0&&t<1) values.push(t);
  }
  const V=values.map(t=>tau*spec.radius_nm*Math.sqrt((D+d*t)*(S+s*t)));
  const a=Math.min(...V),b=Math.max(...V);
  if (!(a>=0.8&&b<=5&&(b<j-1e-10||a>j+1e-10)))
    throw new RangeError('spectral support reaches cutoff or leaves mode range');
  return [a,b];
}

module.exports=function fiberspectrum(input) {
  const {wavelength_nm:w,radius_nm,n_core,n_clad,source,forward,sector,lengths_nm,
    sigma_THz:sigma,intervals:N=32,panels=6,tolerance=1e-5}=input;
  if (![w,radius_nm,sigma,tolerance].every(positive)||tolerance>=1||
      !Number.isInteger(N)||N<24||N>96||N%4||!Number.isInteger(panels)||panels>24||
      !Array.isArray(lengths_nm)||!lengths_nm.length||lengths_nm.length>128||
      [input.port,input.backward,input.half_range_nm].some(x=>x!==undefined))
    throw new RangeError('need a direct forward launch, positive spectral width, 24..96 intervals divisible by four and up to 128 lengths');
  const f0=c/w,step=10*sigma/N;
  if (!(f0>5*sigma&&step>1e-12*f0)) throw new RangeError('unresolved frequency support');
  const support=[c/(f0+5*sigma),c/(f0-5*sigma)];
  const spec={radius_nm,n_core,n_clad,source,forward,sector,lengths_nm,panels};
  const V_range=coverage(spec,...support);
  const rows=[];
  for (let i=0;i<=N;i++) {
    const x=10*(i/N-0.5);
    const wavelength_nm=i===N/2?w:c/(f0+x*sigma);
    const r=fiberbeat({...spec,wavelength_nm});
    rows.push({x,wavelength_nm,r});
  }
  const mid=N/2,center=rows[mid].r,P=center.forward_W;
  const names=center.mode_names,labels=names.join(',');
  if (rows.some(({r})=>r.mode_names.join(',')!==labels))
    throw new RangeError('mode set changes within the spectrum');
  // Composite trapezoid with a density normalized on the retained band.
  function weights(stride) {
    const raw=rows.map(({x},i)=>i%stride?0:Math.exp(-x*x/2)*(i===0||i===N?0.5:1));
    const sum=raw.reduce((a,b)=>a+b,0);
    return raw.map(v=>v/sum);
  }
  const fine=weights(1),coarse=weights(2);
  const average=(a,W)=>a.reduce((sum,x,i)=>sum+W[i]*x,0);
  const active=center.launch.map(z=>Math.hypot(...z)>0);
  const pairs=[];
  for (let i=0;i<names.length;i++) for (let k=i+1;k<names.length;k++) {
    if (!(active[i]&&active[k])) continue;
    const delta=rows.map(({r})=>r.beta_rad_per_nm[i]-r.beta_rad_per_nm[k]);
    const slope=h=>(delta[mid+h]-delta[mid-h])/(2*h*step*tau);
    pairs.push({modes:[names[i],names[k]],delta,slope:slope(1),drift:slope(1)-slope(2)});
  }
  const samples=lengths_nm.map((length_nm,l)=>{
    const flux=rows.map(({r})=>r.samples[l].sector_net_W);
    const value=average(flux,fine),change=value-average(flux,coarse);
    const radial=Math.max(...rows.map(({r})=>Math.abs(r.samples[l].sector_delta_W)));
    const diagnostics=pairs.map(({modes,delta,slope,drift})=>{
      // Use unwrapped phase increments directly, including any whole turns.
      const phase=delta.map(v=>(v-delta[mid])*length_nm);
      const max_step_rad=Math.max(...phase.slice(1).map((v,i)=>Math.abs(v-phase[i])));
      const re=phase.map(Math.cos),im=phase.map(Math.sin);
      const a=average(re,fine),b=average(im,fine);
      const coherence_delta=Math.hypot(a-average(re,coarse),b-average(im,coarse));
      const delay=length_nm*slope;
      const nonlinearity=Math.max(...phase.map((v,i)=>Math.abs(v-tau*delay*rows[i].x*sigma)));
      return {modes,max_step_rad,coherence_delta,delay_ps:delay,delay_delta_ps:length_nm*drift,
        max_nonlinearity_rad:nonlinearity,linear_gaussian:Math.exp(-0.5*(tau*delay*sigma)**2),
        coherence:[a,b],coherence_abs:Math.hypot(a,b)};
    });
    const issues=[];
    if (diagnostics.some(p=>p.max_step_rad>Math.PI/2)) issues.push('beat_phase_step');
    if (diagnostics.some(p=>p.coherence_delta>tolerance)) issues.push('coherence_refinement');
    if (Math.abs(change)>P*tolerance) issues.push('power_refinement');
    if (radial>P*tolerance) issues.push('radial_refinement');
    if (issues.length) for (const pair of diagnostics) pair.coherence=pair.coherence_abs=null;
    return {length_nm,status:issues.length?'unresolved':'computed',issues,
      monochromatic_W:flux[mid],sector_net_W:issues.length?null:value,
      spectral_delta_W:change,max_radial_delta_W:radial,pairs:diagnostics};
  });
  return {method:'gaussian-frequency-fiber',source,wavelength_nm:w,radius_nm,n_core,n_clad,sector,
    forward,forward_W:P,mode_names:names,sigma_THz:sigma,center_THz:f0,step_THz:step,
    support_nm:support,V_range,intervals:N,panels,tolerance,samples};
};
