'use strict';

const add=([a,b],[c,d])=>[a+c,b+d];
const sub=([a,b],[c,d])=>[a-c,b-d];
const scale=([a,b],f)=>[a*f,b*f];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const conj=([a,b])=>[a,-b];
const norm2=([a,b])=>a*a+b*b;
const mag=z=>Math.hypot(...z);
const sum=v=>v.reduce(add,[0,0]);
const finite=Number.isFinite;
const positive=x=>finite(x) && x>0;
const named=x=>typeof x==='string' && x.trim().length>0;
const pair=(x,test)=>Array.isArray(x) && x.length===2 && x.every(test);
const matrix=v=>[v.slice(0,2),v.slice(2)];
const omega=w=>2*Math.PI*299.792458/w;

// Largest eigenvalue of the Hermitian Gram matrix.
function gain([a,b,c,d]) {
  const x=norm2(a)+norm2(c), y=norm2(b)+norm2(d);
  return (x+y)/2+Math.hypot((x-y)/2,...add(mul(conj(a),b),mul(conj(c),d)));
}

// For real x, S = D + R/(x-p) traces C + exp(i*t) A.
// Bound the Gram matrix between successive endpoints by the chord
// interpolation error, using ||G''|| <= 2 ||C* A||_F.
function passivity(D,R,gamma,tol) {
  const A=R.map(([r,i])=>[i/(2*gamma),-r/(2*gamma)]);
  const C=D.map((v,j)=>add(v,A[j]));
  const cross=C.map((_,i)=>{
    const j=i>>1, k=i%2;
    return add(mul(conj(C[j]),A[k]),mul(conj(C[j+2]),A[k+2]));
  });
  const bound=Math.hypot(...cross.flat());
  function at(t) {
    const unit=[Math.cos(t),Math.sin(t)];
    return gain(C.map((v,i)=>add(v,mul(unit,A[i]))));
  }
  let evaluations=0,lower=0,upper=0,limited=false;
  function visit(a,b,left,right,depth) {
    lower=Math.max(lower,left,right);
    const ceiling=Math.max(left,right)+bound*(b-a)**2/4;
    if (ceiling<=1+tol || lower>1+tol || depth>=24 || evaluations>=8192) {
      if (ceiling>1+tol && lower<=1+tol) limited=true;
      upper=Math.max(upper,ceiling);
      return;
    }
    const t=(a+b)/2, g=at(t);
    ++evaluations;
    visit(a,t,left,g,depth+1);
    visit(t,b,g,right,depth+1);
  }
  const first=at(0);
  visit(0,2*Math.PI,first,first,0);
  if (![lower,upper].every(finite)) throw new RangeError('unresolved passivity scale');
  return {status:lower>1+tol?'active':limited?'inconclusive':'bounded',
    gain_lower:lower,gain_upper:upper,evaluations:evaluations+1,tolerance:tol};
}

module.exports=function polefit(input) {
  const {samples,holdout,wavelengths_nm,channels,reference_planes_nm,source,kind,
    reference_delays_fs:delays=[0,0],atol=1e-6,passivity_tolerance:tol=1e-8,
    min_curvature=1e-7}=input;
  if (!pair(channels,named) || channels[0]===channels[1] || !pair(reference_planes_nm,finite) ||
      !pair(delays,finite) || !named(source) || !['synthetic','calculated','fitted','measured'].includes(kind) ||
      ![atol,tol,min_curvature].every(positive) || !Array.isArray(samples) || samples.length<5 ||
      !Array.isArray(holdout) || holdout.length<2 ||
      !Array.isArray(wavelengths_nm) || !wavelengths_nm.length || !wavelengths_nm.every(positive))
    throw new TypeError('need identified two-port fit data, independent holdout, predictions and positive tolerances');
  const meta={method:'shared-single-pole',channels,reference_planes_nm,source,kind,reference_delays_fs:delays};
  const seen=new Set();
  for (const row of [...samples,...holdout]) {
    const w=row?.wavelength_nm;
    if (!positive(w) || seen.has(w) || !pair(row.S,r=>pair(r,z=>pair(z,finite))))
      throw new RangeError('need distinct wavelengths and complex 2x2 matrices');
    for (const key of ['channels','reference_planes_nm','source','kind','reference_delays_fs'])
      if (key in row && JSON.stringify(row[key])!==JSON.stringify(meta[key]))
        throw new TypeError('inconsistent sample '+key);
    seen.add(w);
  }
  const low=samples[0].wavelength_nm, high=samples.at(-1).wavelength_nm;
  if (samples.some((v,i)=>i && v.wavelength_nm<=samples[i-1].wavelength_nm) ||
      [...wavelengths_nm,...holdout.map(r=>r.wavelength_nm)].some(w=>w<low || w>high))
    throw new RangeError('require increasing fit wavelengths without extrapolation');
  const center=(omega(low)+omega(high))/2, span=(omega(low)-omega(high))/2;
  if (!positive(span) || !finite(center)) throw new RangeError('unresolved frequency span');
  const x=w=>(omega(w)-center)/span;
  function rotate(v,w,sign) {
    return v.map((z,i)=>{
      const t=sign*omega(w)*(delays[i>>1]+delays[i%2]);
      if (!(Math.abs(t)*Number.EPSILON<atol)) throw new RangeError('unresolved delay phase');
      return mul(z,[Math.cos(t),Math.sin(t)]);
    });
  }
  const X=samples.map(r=>x(r.wavelength_nm));
  const Y=samples.map(r=>rotate(r.S.flat(),r.wavelength_nm,-1));
  const mean=X.reduce((a,b)=>a+b,0)/X.length;
  const U=X.map(t=>t-mean), ss=U.reduce((s,u)=>s+u*u,0);
  // Remove span{1,x} from x*S and S. Then (x*S)_perp=p*S_perp
  // for every element. No phase unwrap or nonlinear initial guess.
  function affine(v) {
    const slope=scale(sum(v.map((z,i)=>scale(z,U[i]))),1/ss);
    const intercept=sub(scale(sum(v),1/v.length),scale(slope,mean));
    return {slope,intercept,residual:v.map((z,i)=>sub(sub(z,intercept),scale(slope,X[i])))};
  }
  const entries=Y[0].map((_,j)=>Y.map(row=>row[j]));
  let numerator=[0,0], denom=0;
  for (const v of entries) {
    const a=affine(v).residual;
    const b=affine(v.map((z,i)=>scale(z,X[i]))).residual;
    a.forEach((z,i)=>{
      numerator=add(numerator,mul(conj(z),b[i]));
      denom+=norm2(z);
    });
  }
  const curvature=Math.sqrt(denom/samples.length);
  const report={...meta,domain_nm:[low,high],curvature,min_curvature,atol};
  const reject=reason=>({...report,status:'rejected',reason,model:null,predictions:[]});
  if (!finite(curvature)) throw new RangeError('unresolved curvature');
  if (curvature<min_curvature) return reject('unidentified_pole');
  const p=scale(numerator,1/denom);
  const gamma=-p[1], resonance=center+span*p[0];
  if (!p.every(finite) || !(gamma>0)) return reject('unstable_or_unresolved_pole');
  if (!(Math.abs(p[0])<1 && span*gamma>64*Number.EPSILON*center))
    return reject('pole_outside_or_unresolved');
  const detuning=w=>(x(w)-p[0])/gamma;
  const offsets=samples.map(s=>detuning(s.wavelength_nm));
  if (!offsets.some(t=>t>=0.2 && t<=2) || !offsets.some(t=>t<=-0.2 && t>=-2) ||
      !holdout.some(r=>Math.abs(detuning(r.wavelength_nm))<=1))
    return reject('insufficient_line_coverage');
  const D=[],R=[];
  for (const v of entries) {
    const {slope,intercept}=affine(v.map((z,i)=>mul(z,[X[i]-p[0],gamma])));
    D.push(slope);
    R.push(add(intercept,mul(p,slope)));
  }
  function predict(w) {
    const delta=x(w)-p[0];
    const inv=scale([delta,-gamma],1/(delta*delta+gamma*gamma));
    const S=rotate(D.map((v,i)=>add(v,mul(R[i],inv))),w,1);
    return {wavelength_nm:w,S:matrix(S),max_power_gain:gain(S)};
  }
  const errors=rows=>rows.map(({wavelength_nm:w,S})=>{
    const pred=predict(w).S.flat();
    return {wavelength_nm:w,error_F:Math.hypot(...S.flat().map((z,i)=>mag(sub(z,pred[i])))),
      observed_gain:gain(S.flat())};
  });
  report.fit_errors=errors(samples);
  report.holdout_errors=errors(holdout);
  report.passivity=passivity(D,R,gamma,tol);
  if ([...report.fit_errors,...report.holdout_errors].some(r=>r.observed_gain>1+tol))
    return reject('active_observation');
  if (report.fit_errors.some(r=>r.error_F>atol)) return reject('fit_mismatch');
  if (report.holdout_errors.some(r=>r.error_F>atol)) return reject('holdout_mismatch');
  if (report.passivity.status!=='bounded') return reject('passivity_'+report.passivity.status);
  return {...report,status:'accepted',model:{background:matrix(D),
    residue_rad_fs:matrix(R.map(v=>scale(v,span))),pole_rad_fs:[resonance,-span*gamma],
    resonance_nm:2*Math.PI*299.792458/resonance,Q:resonance/(2*span*gamma)},
    predictions:wavelengths_nm.map(predict)};
};
