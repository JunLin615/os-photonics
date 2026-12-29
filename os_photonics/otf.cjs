'use strict';

const tau=2*Math.PI;
const positive=x=>Number.isFinite(x)&&x>0;
const pair=z=>Array.isArray(z)&&z.length===2&&Number.isFinite(z[0])&&Number.isFinite(z[1]);

function rectangular({field,dx_m:dx,dy_m:dy,wavelength_nm,n=1,focal_length_m:f}) {
  if (![dx,dy,wavelength_nm,n,f].every(positive)) throw Error('invalid pupil scales');
  const h=field?.length,w=field?.[0]?.length;
  if (!Array.isArray(field)||!h||!w) throw Error('empty pupil');
  let power=0;
  for (const row of field) {
    if (!Array.isArray(row)||row.length!==w) throw Error('irregular pupil grid');
    for (const z of row) {
      if (!pair(z)) throw Error('expected finite complex amplitudes');
      power+=z[0]*z[0]+z[1]*z[1];
    }
  }
  const scale=wavelength_nm*1e-9*f/n;
  const cutoff=[w*dx/scale,h*dy/scale];
  if (!positive(power)||!cutoff.every(positive)) throw Error('unresolved pupil normalization');
  const cache=new Map();
  // Zero outside the finite grid. Cell area cancels against the DC sum.
  function lag(x,y) {
    if (Math.abs(x)>=w||Math.abs(y)>=h) return [0,0];
    const key=y*(2*w+1)+x;
    if (cache.has(key)) return cache.get(key);
    let re=0,im=0;
    for (let j=Math.max(0,-y);j<Math.min(h,h-y);j++) {
      for (let i=Math.max(0,-x);i<Math.min(w,w-x);i++) {
        const [a,b]=field[j][i], [c,d]=field[j+y][i+x];
        re+=a*c+b*d;
        im+=b*c-a*d;
      }
    }
    const value=[re/power,im/power];
    cache.set(key,value);
    return value;
  }
  function evaluate([fx,fy]) {
    const x=scale*fx/dx, y=scale*fy/dy;
    if (Math.abs(x)>=w||Math.abs(y)>=h) return {otf:[0,0]};
    const ix=Math.floor(x), iy=Math.floor(y), u=x-ix, v=y-iy;
    // Exact rectangular overlap weights for piecewise constant cells.
    let re=0,im=0;
    for (const [j,b] of [[iy,1-v],[iy+1,v]]) for (const [i,a] of [[ix,1-u],[ix+1,u]]) {
      if (!a||!b) continue;
      const [r,s]=lag(i,j);
      re+=a*b*r;
      im+=a*b*s;
    }
    return {otf:[re,im]};
  }
  return {evaluate,diagnostics:{method:'rectangular_pupil',support_bound_per_m:cutoff,
    pupil_intensity_integral_m2:power*dx*dy}};
}

function axis(values) {
  if (!Array.isArray(values)||values.length<2) throw Error('PSF needs two samples per axis');
  const weights=Array(values.length).fill(0);
  let maxStep=0;
  for (let i=0;i<values.length;i++) {
    if (!Number.isFinite(values[i])) throw Error('expected finite coordinates');
    if (!i) continue;
    const step=values[i]-values[i-1];
    if (!positive(step)) throw Error('expected increasing focal coordinates');
    weights[i-1]+=step/2;
    weights[i]+=step/2;
    maxStep=Math.max(step,maxStep);
  }
  return {weights,limit:0.5/maxStep,spacing:1/(values.at(-1)-values[0])};
}

function sampled({psf_per_m2:data,x_m:x,y_m:y,status,diagnostics}) {
  const X=axis(x),Y=axis(y);
  if (!Array.isArray(data)||data.length!==y.length) throw Error('invalid PSF height');
  let dc=0,edge=0;
  const weighted=data.map((row,j)=>{
    if (!Array.isArray(row)||row.length!==x.length) throw Error('invalid PSF width');
    return row.map((value,i)=>{
      if (!Number.isFinite(value)||value<0) throw Error('expected nonnegative PSF');
      const p=value*X.weights[i]*Y.weights[j];
      dc+=p;
      if (!i||!j||i===x.length-1||j===y.length-1) edge+=p;
      return p;
    });
  });
  if (!positive(dc)) throw Error('unresolved PSF integral');
  function evaluate([fx,fy]) {
    let re=0,im=0;
    for (let j=0;j<y.length;j++) for (let i=0;i<x.length;i++) {
      const phase=tau*(fx*x[i]+fy*y[j]);
      re+=weighted[j][i]*Math.cos(phase);
      im-=weighted[j][i]*Math.sin(phase);
    }
    return {otf:[re/dc,im/dc],beyond_step_limit:Math.abs(fx)>X.limit||Math.abs(fy)>Y.limit};
  }
  return {evaluate,diagnostics:{method:'sampled_psf',window_integral:dc,
    edge_weight_fraction:edge/dc,step_limit_per_m:[X.limit,Y.limit],
    inverse_extent_per_m:[X.spacing,Y.spacing],input_status:status??null,
    input_undersampling:diagnostics?.focal_undersampling??null}};
}

module.exports=function otf({source,pupil,psf,frequencies_per_m,phase_floor=1e-12}) {
  if (typeof source!=='string'||!source.trim()||!Array.isArray(frequencies_per_m)||
      !frequencies_per_m.length||!Number.isFinite(phase_floor)||phase_floor<0)
    throw Error('expected source, frequencies and nonnegative phase floor');
  if ((pupil===undefined)===(psf===undefined)) throw Error('choose pupil or psf');
  const {evaluate,diagnostics}=pupil===undefined?sampled(psf):rectangular(pupil);
  if (!Object.values(diagnostics).flat().every(v=>typeof v!=='number'||Number.isFinite(v)))
    throw Error('unresolved sampling diagnostics');
  const samples=frequencies_per_m.map(frequency_per_m=>{
    if (!pair(frequency_per_m)) throw Error('expected [fx,fy] cycles per metre');
    const response=evaluate(frequency_per_m);
    const [a,b]=response.otf, mtf=Math.hypot(a,b);
    if (!Number.isFinite(mtf)) throw Error('unresolved transfer');
    return {frequency_per_m,...response,mtf,phase_rad:mtf>phase_floor?Math.atan2(b,a):null};
  });
  return {source,phase_floor,diagnostics,samples};
};
