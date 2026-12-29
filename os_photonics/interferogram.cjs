"use strict";

const scatterimage=require("./scatterimage.cjs");
const tau=2*Math.PI;
const pair=(p,f)=>Array.isArray(p)&&p.length===2&&p.every(f);
const positive=x=>Number.isFinite(x)&&x>0;
const named=x=>typeof x==="string"&&x.trim();
const complex=p=>pair(p,Number.isFinite);
const add=([a,b],[c,d])=>[a+c,b+d];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const scale=([a,b],s)=>[a*s,b*s];
const conj=([a,b])=>[a,-b];
const power=z=>z.reduce((s,[a,b])=>s+a*a+b*b,0);
const array=(n,fn)=>Array.from({length:n},(_,i)=>fn(i));
const grid=(a,f)=>a.map((row,j)=>row.map((v,i)=>f(v,j,i)));
const full=x=>Math.abs(x-1)<=1e-11;

function maxGap(a) {
  if (!Array.isArray(a)||a.length<2||!a.every(Number.isFinite))
    throw Error("expected physical image coordinates");
  let max=0;
  for (let i=1;i<a.length;i++) {
    const gap=a[i]-a[i-1];
    if (!positive(gap)) throw Error("image coordinates must increase");
    max=Math.max(max,gap);
  }
  return max;
}

// On an intersected interval integrate the two linear basis functions
// against exp(-i 2π f x) exactly. The slope integral uses i sinc'(u).
function bins(axis,count,center,pitch,width,f) {
  return array(count,j=>{
    const mid=center+(j-(count-1)/2)*pitch;
    const lo=mid-width/2, hi=mid+width/2, pieces=[];
    if (!(hi>lo)) throw Error("unresolved pixel position");
    for (let i=0;i+1<axis.length;i++) {
      const left=Math.max(lo,axis[i]), right=Math.min(hi,axis[i+1]);
      if (right<=left) continue;
      const d=right-left, gap=axis[i+1]-axis[i], half=d/(2*gap);
      const t=(left-axis[i]+d/2)/gap;
      const u=Math.PI*f*d, phase=-tau*f*(left+d/2);
      const sinc=u===0?1:Math.sin(u)/u;
      const derivative=Math.abs(u)<.001 ? u*(-1/3+u*u/30) : (Math.cos(u)-sinc)/u;
      const carrier=[Math.cos(phase),Math.sin(phase)];
      const coefficients=[mul(carrier,[(1-t)*sinc,-half*derivative]),
                          mul(carrier,[t*sinc,half*derivative])];
      const delta=half/Math.sqrt(3);
      pieces.push({i,d,coefficients,nodes:[t-delta,t+delta]});
    }
    return pieces;
  });
}

function integrate(field,X,Y,ref,area,floor) {
  let covered=0,signal=0,cross=[0,0];
  for (const y of Y) for (const x of X) {
    const d=x.d*y.d;
    covered+=d;
    for (let k=0;k<ref.length;k++) {
      const a=field[y.i][x.i][k], b=field[y.i][x.i+1][k];
      const c=field[y.i+1][x.i][k], e=field[y.i+1][x.i+1][k];
      const combine=(v,w,u)=>add(mul(v,u[0]),mul(w,u[1]));
      const weighted=combine(combine(a,b,x.coefficients),combine(c,e,x.coefficients),y.coefficients);
      cross=add(cross,scale(mul(weighted,conj(ref[k])),d));
      // Two Gauss points integrate the squared linear field in each axis.
      for (const u of x.nodes) for (const v of y.nodes) {
        const lower=add(scale(a,1-u),scale(b,u));
        const upper=add(scale(c,1-u),scale(e,u));
        signal+=power([add(scale(lower,1-v),scale(upper,v))])*d/4;
      }
    }
  }
  const coverage=covered/area,reference=power(ref)*covered;
  const dc=signal+reference, modulation=2*Math.hypot(...cross);
  if (![coverage,dc,modulation].every(Number.isFinite)||coverage>1+1e-11||
      modulation>dc*(1+1e-10)) throw Error("unresolved pixel integral");
  return {coverage,signal_W:signal,reference_W:reference,cross_W:cross,
    visibility:dc?modulation/dc:null,peak_phase_rad:modulation>floor*dc?Math.atan2(cross[1],cross[0]):null};
}

module.exports=function interferogram({image,reference,phase_rad,visibility_floor=1e-12}) {
  const {source,x_m:x,y_m:y,analyzer,detector}=image;
  const {field_sqrt_W_per_m:incident,frequency_per_m:f}=reference;
  const {shape,center_m:center,pitch_m:pitch,active_m:active=pitch}=detector;
  if (!Number.isFinite(visibility_floor)||visibility_floor<0||visibility_floor>1)
    throw Error("expected visibility_floor in [0,1]");
  if (!named(source)||!named(reference.source)||!pair(incident,complex)||!pair(f,Number.isFinite)||
      !Array.isArray(phase_rad)||!phase_rad.length||!phase_rad.every(Number.isFinite))
    throw Error("expected image and reference provenance, Jones field, tilt and phase list");
  if (!pair(shape,v=>Number.isSafeInteger(v)&&v>0)||!pair(center,Number.isFinite)||
      !pair(pitch,positive)||!pair(active,positive)||active.some((v,i)=>v>pitch[i])||
      !positive(active[0]*active[1])||shape[0]*shape[1]*phase_rad.length>1e6)
    throw Error("invalid or oversized pixel geometry");
  if (analyzer!==undefined&&(!pair(analyzer,complex)||Math.abs(power(analyzer)-1)>1e-12))
    throw Error("expected unit Jones analyzer");
  const gaps=[maxGap(x),maxGap(y)];
  const [ny,nx]=shape;
  if ((x.length+nx)*(y.length+ny)>2e6||nx*x.length+ny*y.length>2e7)
    throw Error("oversized image/pixel integration");
  const computed=image.task==="scatterimage";
  if (!computed&&image.task!=="sampled") throw Error("choose scatterimage or sampled signal");
  const wavelength=computed?image.device.wavelength_nm:image.wavelength_nm;
  const host=(computed?image.device.background_n:image.background_n)??1;
  const sine=Math.hypot(...f)*wavelength*1e-9/host;
  if (!positive(wavelength)||!positive(host)||!(sine<1))
    throw Error("expected propagating reference tilt and positive wavelength and index");
  const result=computed?scatterimage(image):image;
  if (computed&&result.status==="source_unresolved") return result;
  const field=result.field_sqrt_W_per_m;
  if (!Array.isArray(field)||field.length!==y.length||!field.every(row=>
      Array.isArray(row)&&row.length===x.length&&row.every(z=>pair(z,complex))))
    throw Error("expected complete [y][x] complex Jones field");
  const project=z=>analyzer?[add(mul(conj(analyzer[0]),z[0]),mul(conj(analyzer[1]),z[1]))]:z;
  const ref=project(incident), signal=grid(field,project);
  const area=active[0]*active[1];
  function run(X,Y,values) {
    const xs=bins(X,nx,center[0],pitch[0],active[0],f[0]);
    const ys=bins(Y,ny,center[1],pitch[1],active[1],f[1]);
    return ys.map(row=>xs.map(col=>integrate(values,col,row,ref,area,visibility_floor)));
  }
  const pixels=run(x,y,signal);
  const complete=pixels.every(row=>row.every(p=>full(p.coverage)));
  const frames=phase_rad.map(phase=>{
    const c=Math.cos(phase),s=Math.sin(phase);
    let covered_active_W=0,roundoff_W=0;
    const pixel_covered_W=grid(pixels,p=>{
      const w=p.signal_W+p.reference_W+2*(p.cross_W[0]*c+p.cross_W[1]*s);
      roundoff_W+=Math.max(0,-w);
      covered_active_W+=Math.max(0,w);
      return Math.max(0,w);
    });
    const pixel_W=grid(pixels,(p,j,i)=>full(p.coverage)?pixel_covered_W[j][i]:null);
    if (!Number.isFinite(covered_active_W)) throw Error("nonfinite integrated signal");
    return {phase_rad:phase,pixel_W,pixel_covered_W,covered_active_W,roundoff_W,
      active_W:complete?covered_active_W:null};
  });
  let coarsening=null;
  if (x.length>2||y.length>2) {
    const keep=(_,i,a)=>i%2===0||i===a.length-1;
    const coarse=run(x.filter(keep),y.filter(keep),signal.filter(keep).map(r=>r.filter(keep)));
    let signal_l1_W=0,cross_l1_W=0;
    pixels.forEach((row,j)=>row.forEach((p,i)=>{
      const q=coarse[j][i];
      signal_l1_W+=Math.abs(p.signal_W-q.signal_W);
      cross_l1_W+=Math.hypot(p.cross_W[0]-q.cross_W[0],p.cross_W[1]-q.cross_W[1]);
    }));
    coarsening={signal_l1_W,cross_l1_W,all_phase_l1_bound_W:signal_l1_W+2*cross_l1_W};
  }
  const areaCovered=pixels.flat().reduce((s,p)=>s+p.coverage*area,0);
  return {source,reference_source:reference.source,visibility_floor,status:complete?"covered":"partial",
    pixels,frames,diagnostics:{reference_sine:sine,
      fov_m2:ny*nx*pitch[0]*pitch[1],active_m2:ny*nx*area,covered_active_m2:areaCovered,
      reference_cycles_per_max_gap:f.map((v,i)=>Math.abs(v)*gaps[i]),coarsening,
      optical:computed?result.optical:null,image_sampling:computed?result.diagnostics:null,
      intensity_interpolation_W:computed?result.detector.covered_active_W:null}};
};
