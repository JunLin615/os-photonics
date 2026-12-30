'use strict';

const multiport = require('./multiport.cjs');
const array = (n,f) => Array.from({length:n},(_,i) => f(i));
const named = s => typeof s==='string' && s.trim().length>0;
const vector = (x,n,test) => Array.isArray(x) && x.length===n && x.every(test);
const complex = x => vector(x,2,Number.isFinite);
const zero = [0,0];
const unit = (i,j) => [Number(i===j),0];
const add = ([a,b],[c,d]) => [a+c,b+d];
const sub = ([a,b],[c,d]) => [a-c,b-d];
const mul = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c];
const abs = z => Math.hypot(...z);
const norm = v => Math.max(...v.map(abs));
const inf = M => Math.max(...M.map(row => row.reduce((s,z) => s+abs(z),0)));
const power = v => v.reduce((s,[a,b]) => s+a*a+b*b,0);
const apply = (M,v) => M.map(row => row.reduce((s,z,i) => add(s,mul(z,v[i])),zero));

// Eliminate [A | B | I] with partial pivoting. The extra identity block
// gives the inverse infinity norm without using the driven response as a proxy.
function eliminate(A,B,floor) {
  const n=A.length, m=B[0].length;
  const rows=A.map((r,i) => r.concat(B[i],array(n,j => unit(i,j))));
  for (let k=0;k<n;k++) {
    let p=k;
    for (let i=k+1;i<n;i++) if (abs(rows[i][k])>abs(rows[p][k])) p=i;
    [rows[p],rows[k]]=[rows[k],rows[p]];
    const pivot=rows[k][k], size=abs(pivot);
    if (!(size>floor)) return null;
    const factor=[pivot[0]/size/size,-pivot[1]/size/size];
    for (let j=k+1;j<rows[k].length;j++) rows[k][j]=mul(rows[k][j],factor);
    for (let i=0;i<n;i++) if (i!==k) {
      const v=rows[i][k];
      for (let j=k+1;j<rows[i].length;j++) rows[i][j]=sub(rows[i][j],mul(v,rows[k][j]));
    }
  }
  return {response:rows.map(row => row.slice(n,n+m)),inverse:rows.map(row => row.slice(n+m))};
}


// C_ij = E[a_i conj(a_j)]. Normalize by each nonzero diagonal before
// pivoting so a weak channel cannot hide behind a much stronger one.
function checkCoherence(c,channels,planes,w) {
  const n=channels.length, C=c?.C_W_m, E=c?.absolute_error_W_m;
  if (!named(c?.source)||!['synthetic','calculated','measured'].includes(c.kind)||
      c.wavelength_nm!==w||!vector(c.channels,n,(v,i)=>v===channels[i])||
      !vector(c.reference_planes_nm,n,(v,i)=>v===planes[i])||
      !vector(C,n,row=>vector(row,n,complex))||
      !vector(E,n,row=>vector(row,n,x=>Number.isFinite(x)&&x>=0)))
    throw new TypeError('need coherence provenance, matched wavelength, channels and planes, C and error bounds');
  const scale=C.map((row,i)=>Math.sqrt(row[i][0]));
  const tol=64*n*Number.EPSILON;
  const A=C.map((row,i)=>row.map(([x,y],j)=>{
    const [u,v]=C[j][i];
    if (x!==u||y!==-v||E[i][j]!==E[j][i]||C[i][i][0]<0)
      throw new RangeError('require Hermitian coherence, nonnegative diagonal and symmetric errors');
    if (scale[i]===0||scale[j]===0) {
      if (x!==0||y!==0) throw new RangeError('zero power requires zero coherence');
      return zero;
    }
    const a=Math.min(scale[i],scale[j]),b=Math.max(scale[i],scale[j]);
    const z=[x/a/b,y/a/b];
    if (!(abs(z)<=1+tol)) throw new RangeError('coherence exceeds pairwise power bound');
    return z;
  }));
  const active=array(n,i=>i);
  while (active.length) {
    const k=active.reduce((i,j)=>A[i][i][0]>=A[j][j][0]?i:j);
    const pivot=A[k][k][0];
    if (pivot<=tol) {
      if (active.some(i=>active.some(j=>abs(A[i][j])>tol)))
        throw new RangeError('coherence is not positive semidefinite');
      break;
    }
    active.splice(active.indexOf(k),1);
    for (const i of active) for (const j of active) {
      const [x,y]=mul(A[i][k],A[k][j]);
      A[i][j]=sub(A[i][j],[x/pivot,y/pivot]);
    }
  }
  return {normalized_psd_tolerance:tol,numerical_rank:n-active.length};
}


// Linear response to [P0,P1,Re C01,Im C01], in this order.
// The sign follows C01=E[a0 conj(a1)], so tr(M C) uses M01 C10.
const coefficients=M=>[M[0][0][0],M[1][1][0],2*M[0][1][0],2*M[0][1][1]];
function conditioned(c,models) {
  const {monitors,C_W_m:C,absolute_error_W_m:E}=c;
  if (C.length!==2||!Array.isArray(monitors)||!monitors.length||monitors.length>8)
    throw new RangeError('use two external drives and 1..8 simultaneous monitors');
  const allowed=['outgoing','link_losses','component_deficits'];
  const rows=monitors.map(r=>{
    if (!named(r?.source)||!allowed.includes(r.quantity)||!Number.isInteger(r.index)||
        !models[r.quantity][r.index]||!vector(r.range_W_m,2,Number.isFinite)||
        r.range_W_m[0]>r.range_W_m[1]||(r.quantity!=='component_deficits'&&r.range_W_m[0]<0))
      throw new RangeError('need sourced indexed monitor with a hard power interval');
    return coefficients(models[r.quantity][r.index]);
  });
  if (monitors.some(r=>r.saturated!==false))
    return {status:'unresolved',reason:'monitor not confirmed unsaturated'};
  const [[l,h],[r,t]]=array(2,i=>[Math.max(0,C[i][i][0]-E[i][i]),C[i][i][0]+E[i][i]]);
  const [x,y]=C[0][1],radius=E[0][1];

  // Exact support over the PSD cone with boxed diagonals only:
  // max a P + b Q + k sqrt(P Q). By homogeneity a maximum
  // occurs on the boundary. Each edge is quadratic in sqrt(power).
  function edge(a,b,P,L,H,k) {
    const root=Math.sqrt(P),q=b>=0?Math.sqrt(H):
      Math.max(Math.sqrt(L),Math.min(Math.sqrt(H),-k*root/(2*b)));
    return a*P+b*q*q+k*root*q;
  }
  function support([a,b,d,e]) {
    const k=Math.hypot(d,e);
    const psd=Math.max(edge(a,b,l,r,t,k),edge(a,b,h,r,t,k),
      edge(b,a,r,l,h,k),edge(b,a,t,l,h,k));
    // Alternative relaxation keeps the calibration disk but drops PSD.
    const disk=a*(a>=0?h:l)+b*(b>=0?t:r)+d*x+e*y+k*radius;
    return Math.min(psd,disk);
  }
  const size=v=>Math.max(...v.map(Math.abs));
  const scales=rows.map(size);
  function bound(M,sign) {
    const target=coefficients(M).map(v=>v*sign), scale=size(target);
    const weights=rows.map(()=>0);
    function evaluate() {
      const residual=target.slice();
      let reported=0,magnitude=0;
      for (let j=0;j<rows.length;j++) {
        const w=weights[j],term=w*monitors[j].range_W_m[Number(w>=0)];
        reported+=term;
        magnitude+=Math.abs(term)+Math.abs(w)*scales[j]*(h+t);
        for (let i=0;i<4;i++) residual[i]-=w*rows[j][i];
      }
      return reported+support(residual)+256*Number.EPSILON*(magnitude+scale*(h+t));
    }
    let best=evaluate();
    // Every multiplier gives an outer bound. Limited coordinate search
    // can miss a tighter certificate, without assuming a feasible witness.
    for (let pass=0;pass<2&&scale>0;pass++) for (let j=0;j<rows.length;j++) {
      if (scales[j]===0) continue;
      let chosen=weights[j],hi=16*scale/scales[j],lo=-hi;
      if (!Number.isFinite(hi)) continue;
      function trial(w) {
        weights[j]=w;
        const value=evaluate();
        if (value<best) {best=value;chosen=w;}
        return value;
      }
      trial(0);trial(sign);
      for (let n=0;n<30;n++) {
        const left=(2*lo+hi)/3,right=(lo+2*hi)/3;
        if (trial(left)<=trial(right)) hi=right;
        else lo=left;
      }
      weights[j]=chosen;
    }
    if (!Number.isFinite(best)) throw new RangeError('unresolved monitor scale');
    return {upper_W_m:best,weights};
  }
  let conflict=rows.some((_,i)=>scales[i]===0&&
    (monitors[i].range_W_m[0]>0||monitors[i].range_W_m[1]<0));
  function interval(M) {
    const negative=bound(M,-1),positive=bound(M,1);
    const range_W_m=[-negative.upper_W_m,positive.upper_W_m];
    if (range_W_m[0]>range_W_m[1]) conflict=true;
    return {range_W_m,negative,positive};
  }
  const ranges={incident:interval(models.incident),external_deficit:interval(models.external_deficit)};
  for (const key of allowed) ranges[key]=models[key].map(interval);
  return {status:conflict?'inconsistent_or_numerical_failure':'outer_only',...ranges};
}

function powerEstimator(c) {
  const {C_W_m:C,absolute_error_W_m:E}=c;
  const n=C.length;
  const maxAmp=C.map((row,i)=>Math.sqrt(row[i][0]+E[i][i]));
  function estimate(M) {
    let value=0,low=0,high=0;
    for (let i=0;i<n;i++) for (let j=0;j<=i;j++) {
      const m=M[i][j], center=mul(m,C[j][i])[0];
      const r=abs(m)*E[i][j];
      if (i===j) {
        const a=m[0]*Math.max(0,C[i][i][0]-E[i][i]);
        const b=m[0]*(C[i][i][0]+E[i][i]);
        value+=center; low+=Math.min(a,b); high+=Math.max(a,b);
      } else {
        // Intersect projected disk bounds with Cauchy-Schwarz. Do not
        // assume every pair can attain its extremum simultaneously.
        const cap=abs(m)*maxAmp[i]*maxAmp[j];
        value+=2*center;
        low+=2*Math.max(center-r,Math.min(center,-cap));
        high+=2*Math.min(center+r,Math.max(center,cap));
      }
    }
    if (![value,low,high].every(Number.isFinite)) throw new RangeError('unresolved ensemble scale');
    return {value_W_m:value,range_W_m:[low,high]};
  }
  return estimate;
}

function ensemble(c,diagnostics,ops,S) {
  const n=S.length,estimate=powerEstimator(c);
  const models={...ops,incident:array(n,i=>array(n,j=>unit(i,j))),
    outgoing:S.map(row=>row.map(([x,y])=>row.map(z=>mul([x,-y],z))))};
  const incident=estimate(models.incident);
  const outgoing=models.outgoing.map(estimate);
  const component_deficits=ops.component_deficits.map(estimate),link_losses=ops.link_losses.map(estimate);
  const balance_error_W_m=outgoing.concat(component_deficits,link_losses)
    .reduce((s,t)=>s-t.value_W_m,incident.value_W_m);
  if (!Number.isFinite(balance_error_W_m)) throw new RangeError('unresolved mean power balance');
  return {evidence:c,...diagnostics,incident,outgoing,component_deficits,link_losses,
    ...(c.monitors===undefined?{}:{conditioned:conditioned(c,models)}),
    external_deficit:estimate(ops.external_deficit),balance_error_W_m};
}


// Reciprocal scalar transfer at fixed reference planes. Interpolate
// in ordinary optical frequency (THz), without unwrapping the phase.
function sampledLink(link,w) {
  if (link?.through_table===undefined) return link;
  const table=link.through_table;
  const samples=table?.samples,K=table?.curvature_per_THz2;
  if (link.through!==undefined||!['measured','calculated','synthetic','fitted'].includes(table?.kind)||
      !named(table?.bound_source)||!Number.isFinite(K)||K<0||
      !Array.isArray(samples)||samples.length<2||samples.length>4096||
      !samples.every((s,j)=>Number.isFinite(s?.wavelength_nm)&&s.wavelength_nm>0&&
        (!j||s.wavelength_nm>samples[j-1].wavelength_nm)&&complex(s.through)&&
        abs(s.through)<=1+16*Number.EPSILON&&Number.isFinite(s.absolute_error)&&s.absolute_error>=0))
    throw new TypeError('need a passive ordered link table, entry errors and sourced frequency curvature');
  const j=samples.findIndex(s=>s.wavelength_nm>=w);
  if (j<0||w<samples[0].wavelength_nm) throw new RangeError('link table does not cover wavelength');
  const b=samples[j],i=w===b.wavelength_nm?j:j-1,a=samples[i];
  // Factored frequency differences avoid subtracting nearby large values.
  const left=299792.458/w*((w-a.wavelength_nm)/a.wavelength_nm);
  const right=299792.458/w*((b.wavelength_nm-w)/b.wavelength_nm);
  const u=i===j?0:left/(left+right);
  const through=a.through.map((v,k)=>(1-u)*v+u*b.through[k]);
  const sample_error=(1-u)*a.absolute_error+u*b.absolute_error;
  const interpolation_error=K*left*right/2;
  const radius=sample_error+interpolation_error;
  if (!Number.isFinite(radius)) throw new RangeError('unresolved link frequency scale');
  return {...link,through,interpolation:{indices:[i,j],weight_right:u,sample_error,interpolation_error,radius}};
}


// Norms below are either deterministic magnitudes or RMS amplitudes
// for a single fixed circuit under stationary illumination.
function circulating(links,inside,labels,radii,weights,g,basis,drive,c) {
  const estimate=c?powerEstimator(c):null;
  const nominal=inside.map(j=>{
    if (!c) {
      const v=abs(drive.b[j]);
      return [v,v];
    }
    const row=basis.map(column=>column.b[j]);
    const gram=row.map(([x,y])=>row.map(z=>mul([x,-y],z)));
    return estimate(gram).range_W_m.map(x=>Math.sqrt(Math.max(0,x)));
  });
  // u >= |b'| implies |b'_i - b_i| <= sum_j weights_ij u_mate(j).
  // Each iterate is a valid envelope even if convergence is slow.
  const error=u=>weights.map(row=>row.reduce((s,w,j)=>s+w*u[j^1],0));
  const limit=Math.max(...nominal.map(v=>v[1]))/(1-g);
  let upper=inside.map(()=>limit);
  for (let k=0;k<16;k++) {
    const delta=error(upper);
    upper=upper.map((x,i)=>Math.min(x,nominal[i][1]+delta[i]));
  }
  const delta=error(upper);
  const outgoing=nominal.map(([lo],i)=>[Math.max(0,lo-delta[i])**2,upper[i]**2]);
  const linkPower=links.map((link,k)=>{
    const a=abs(link.through),r=radii[2*k];
    return [Math.max(0,a-r)**2,(a+r)**2];
  });
  const internal=inside.map((j,i)=>{
    const transmission=linkPower[Math.floor(i/2)];
    return {channel:labels[j],outgoing_W_m:outgoing[i],
      incident_W_m:transmission.map((x,k)=>x*outgoing[i^1][k])};
  });
  const link_losses_W_m=linkPower.map(([lo,hi],j)=>{
    const [a,b]=outgoing[2*j].map((v,k)=>v+outgoing[2*j+1][k]);
    // Do not assume the true coefficient stays passive if the supplied
    // error disk extends outside the unit circle.
    return [(1-hi)*(hi>1?b:a),(1-lo)*(lo>1?a:b)];
  });
  if (![...internal.flatMap(x=>x.incident_W_m.concat(x.outgoing_W_m)),
        ...link_losses_W_m.flat()].every(Number.isFinite)) throw new RangeError('unresolved internal power scale');
  return {mode:c?'ensemble':'coherent',internal,link_losses_W_m};
}

// Let e = delta P b' denote the additional wave at the internal inputs.
// For true outgoing b', b' = b + T_II A^-1 e. Bound its infinity norm
// using the absolute row sums weighted by the per-link error radii.
function linkBounds(links,inside,outside,T,inverse,basis,maxGain,labels,drive,c) {
  const radii=links.flatMap(link=>Array(2).fill(link.through_table?link.interpolation.radius:0));
  const weights=i=>radii.map((r,j)=>{
    if (!r) return 0;
    const z=inside.reduce((v,k,l)=>add(v,mul(T[i][k],inverse[l][j])),zero);
    return r*abs(z);
  });
  const rowSum=row=>row.reduce((s,x)=>s+x,0);
  const internalWeights=inside.map(weights);
  const feedback_factor=Math.max(...internalWeights.map(rowSum));
  if (!Number.isFinite(feedback_factor)) throw new RangeError('nonfinite link error gain');
  if (feedback_factor>=1-128*Number.EPSILON)
    return {status:'unresolved',feedback_factor,reason:'feedback contraction not established'};
  const waves=basis.map(({b})=>norm(inside.map(j=>b[j]))/(1-feedback_factor));
  const entry_bounds=outside.map(i=>{
    const g=rowSum(weights(i));
    return waves.map(x=>x*g);
  });
  const frobenius_bound=Math.hypot(...entry_bounds.flat());
  const power_gain_upper=(Math.sqrt(maxGain)+frobenius_bound)**2;
  if (!Number.isFinite(power_gain_upper)) throw new RangeError('unresolved circuit power gain');
  return {status:'bounded',feedback_factor,entry_bounds,frobenius_bound,power_gain_upper,
    passivity_bound_met:power_gain_upper<=1,
    power_ranges:circulating(links,inside,labels,radii,internalWeights,feedback_factor,basis,drive,c)};
}


// Ideal lossless analyzer on two outgoing power channels. Combine
// the complex rows BEFORE taking magnitudes for link perturbations.
function readout(spec,channels,planes,S,incident,c,links,bounds,T,inverse,inside,outside) {
  const {source,channels:pair,reference_planes_nm,mode}=spec??{};
  if (!named(source)||!vector(pair,2,named)||pair[0]===pair[1]||
      !vector(mode,2,complex)||Math.abs(power(mode)-1)>1e-12)
    throw new TypeError('need sourced pair and normalized complex analyzer mode');
  const ids=pair.map(label=>channels.indexOf(label));
  if (ids.includes(-1)||!vector(reference_planes_nm,2,(v,i)=>v===planes[ids[i]]))
    throw new RangeError('readout needs matching external channels and reference planes');
  const estimate=c?powerEstimator(c):null;
  const conj=([x,y])=>[x,-y];
  const [u,v]=mode;
  const calibration=spec.phase_calibration;
  if (calibration!==undefined&&(!named(calibration?.source)||
      !vector(calibration.offset_rad,2,x=>Number.isFinite(x)&&Math.abs(x)<=1e6)||
      calibration.offset_rad[0]>calibration.offset_rad[1]))
    throw new TypeError('supply a calibration source and ordered unwrapped phase offsets in radians');

  // Extremize |A + exp(-i delta) B|² or its expectation. Both
  // complementary outputs have this form up to an overall phase.
  const candidates=cross=>phaseCandidates(cross,calibration);
  const shifted=(a,b,d)=>add(a,mul([Math.cos(d),-Math.sin(d)],b));
  const peak=(a,b)=>Math.max(...candidates(mul(conj(a),b)).map(d=>abs(shifted(a,b,d))));
  function sweep(a,b) {
    const cross=c?apply([b],apply(c.C_W_m,a.map(conj)))[0]:
      mul(conj(apply([a],incident)[0]),apply([b],incident)[0]);
    const values=candidates(cross).map(d=>{
      const row=a.map((x,i)=>shifted(x,b[i],d));
      const value=c?estimate(row.map(x=>row.map(y=>mul(conj(x),y)))).value_W_m:
        power(apply([row],incident));
      return {offset_rad:d,value_W_m:Math.max(0,value)};
    });
    values.sort((x,y)=>x.value_W_m-y.value_W_m);
    const ends=[values[0],values.at(-1)];
    // Entrywise hard bounds on the input moment. Maxima for separate
    // entries need not occur at a common calibration offset.
    let radius=0;
    if (c) {
      const h=a.map((x,i)=>peak(x,b[i]));
      h.forEach((x,i)=>h.forEach((y,j)=>{radius+=x*y*c.absolute_error_W_m[i][j];}));
    }
    // A periodic null evaluated at 2*pi can leave a tiny nonzero
    // residual. Pad relative to the pre-interference power scale.
    const scale=a.reduce((s,x,i)=>s+(abs(x)+abs(b[i]))*
      (c?Math.sqrt(c.C_W_m[i][i][0]+c.absolute_error_W_m[i][i]):abs(incident[i])),0);
    const padding=64*Number.EPSILON*(1+Math.max(...calibration.offset_rad.map(Math.abs)))*scale**2;
    const range=[Math.max(0,ends[0].value_W_m-radius-padding),ends[1].value_W_m+radius+padding];
    if (!range.every(Number.isFinite)) throw new RangeError('unresolved phase sweep');
    return {cross_W_m:cross,nominal_phase_extrema:ends,input_error_W_m:radius,roundoff_padding_W_m:padding,range};
  }
  function project(weights,vary=false) {
    const scaled=(M,k)=>M[ids[k]].map(x=>mul(weights[k],x));
    const a=scaled(S,0),b=scaled(S,1);
    const row=a.map((x,i)=>add(x,b[i]));
    let nominal;
    if (c) {
      nominal=estimate(row.map(x=>row.map(y=>mul(conj(x),y))));
    } else {
      const amplitude=apply([row],incident)[0];
      const value_W_m=power([amplitude]);
      if (!Number.isFinite(value_W_m)) throw new RangeError('unresolved readout amplitude');
      nominal={amplitude,value_W_m,range_W_m:[value_W_m,value_W_m]};
    }
    const result={response:row,nominal};
    let interval=nominal.range_W_m;
    if (vary) {
      const {range,...extrema}=sweep(a,b);
      Object.assign(result,extrema);
      interval=range;
    }
    if (bounds&&bounds.status!=='bounded') return {...result,status:'unresolved',range_W_m:null};
    let error=0;
    if (bounds) {
      const rows=outside.map(i=>T[i]);
      const x=scaled(rows,0),y=scaled(rows,1);
      const outgoing=bounds.power_ranges.internal;
      for (let j=0;j<inside.length;j++) {
        const link=links[Math.floor(j/2)];
        if (!link.through_table) continue;
        const transfer=r=>inside.reduce((s,k,l)=>add(s,mul(r[k],inverse[l][j])),zero);
        const p=transfer(x),q=transfer(y);
        const gain=vary?peak(p,q):abs(add(p,q));
        error+=gain*link.interpolation.radius*Math.sqrt(outgoing[j^1].outgoing_W_m[1]);
      }
    }
    const [lo,hi]=interval.map(p=>Math.sqrt(Math.max(0,p)));
    const range_W_m=[Math.max(0,lo-error)**2,(hi+error)**2];
    if (!range_W_m.every(Number.isFinite)) throw new RangeError('unresolved readout bound');
    return {...result,status:'bounded',link_amplitude_error_sqrt_W_m:error,range_W_m};
  }
  const selected=project([conj(u),conj(v)],!!calibration);
  const rejected=project([[-v[0],-v[1]],u],!!calibration);
  const result={evidence:spec,selected,rejected};
  if (!calibration) return result;
  const one=[1,0],x=project([one,zero]),y=project([zero,one]);
  const pairValue=x.nominal.value_W_m+y.nominal.value_W_m;
  const pairRange=x.range_W_m?x.range_W_m.map((p,i)=>p+y.range_W_m[i]):null;
  if (!Number.isFinite(pairValue)||pairRange?.some(p=>!Number.isFinite(p)))
    throw new RangeError('unresolved analyzer total');
  result.pair_power={value_W_m:pairValue,range_W_m:pairRange};
  result.balance_error_W_m=selected.nominal.value_W_m+rejected.nominal.value_W_m-pairValue;
  return result;
}

function phaseCandidates(cross,calibration) {
  const [lo,hi]=calibration.offset_rad;
  const points=[lo,hi];
  const tau=2*Math.PI,phi=Math.atan2(cross[1],cross[0]);
  for (const a of [phi,phi+Math.PI]) {
    const d=a+tau*Math.ceil((lo-a)/tau);
    if (d>=lo&&d<=hi) points.push(d);
  }
  return points;
}


// Integrate power over disjoint flat frequency bins. A full-turn
// analyzer sweep at each center gives a first harmonic and uniform
// uncertainty bounds, even if a bin spans many differential cycles.
function bandReadout(band,solve) {
  const {bins,source,phase_calibration:cal}=band??{};
  if (!named(source)||!named(cal?.source)||
      !vector(cal.offset_rad,2,x=>Number.isFinite(x)&&Math.abs(x)<=1e6)||
      cal.offset_rad[0]>cal.offset_rad[1]||!Array.isArray(bins)||!bins.length||bins.length>32)
    throw new TypeError('need source, common calibration and 1..32 frequency bins');
  const info={method:'flat-frequency-bin-circuit-analyzer',source,phase_calibration:cal};
  let last=-Infinity,lastCenter=0,identity;
  const records=[];
  for (const bin of bins) {
    const {center,width_THz:w,differential_delay_ps:delay,profile_error_W_m:profile}=bin??{};
    const f=299792.458/center?.wavelength_nm,x=Math.PI*w*delay;
    if (!named(bin?.source)||!Number.isFinite(f)||!Number.isFinite(w)||w<0||f<=w/2||
        !Number.isFinite(delay)||Math.abs(x)>1e7||!Number.isFinite(profile)||profile<0||
        f<=lastCenter||f-w/2<last-16*Number.EPSILON*f||!center?.readout||
        center.band_readout!==undefined||center.readout.phase_calibration!==undefined||
        center.incident_coherence?.monitors!==undefined||
        (center.incident===undefined&&center.incident_coherence===undefined))
      throw new TypeError('need increasing disjoint bins, explicit integrated drives, readout and profile bounds');
    const key=JSON.stringify([center.readout.channels,center.readout.reference_planes_nm]);
    if (identity!==undefined&&key!==identity) throw new RangeError('same analyzer channel pair and planes required');
    identity=key;
    last=f+w/2;
    lastCenter=f;
    const q=solve({...center,readout:{...center.readout,phase_calibration:{
      source:'full-turn support for bin integration',offset_rad:[0,2*Math.PI]}}});
    if (q.status!=='solved'||q.readout.selected.status!=='bounded')
      return {...info,status:'unresolved',failed_bin:records.length,reason:'center circuit or link bound unresolved'};
    const sinc=x===0?1:Math.sin(x)/x;
    const rec={source:bin.source,frequency_THz:f,width_THz:w,differential_delay_ps:delay,
      profile_error_W_m:profile,sinc,pair_center_W_m:q.readout.pair_power.value_W_m};
    for (const key of ['selected','rejected']) {
      const p=q.readout[key], [min,max]=p.nominal_phase_extrema;
      const dc=(min.value_W_m+max.value_W_m)/2;
      const cross=p.cross_W_m.map(v=>sinc*v);
      const e=p.link_amplitude_error_sqrt_W_m,r=p.input_error_W_m+p.roundoff_padding_W_m;
      const error=r+2*Math.sqrt(max.value_W_m+r)*e+e*e+profile;
      if (![dc,...cross,error].every(Number.isFinite)) throw new RangeError('unresolved bin power');
      rec[key]={dc_W_m:dc,cross_W_m:cross,error_W_m:error};
    }
    records.push(rec);
  }
  function aggregate(key) {
    const dc=records.reduce((s,r)=>s+r[key].dc_W_m,0);
    const cross=records.reduce((s,r)=>add(s,r[key].cross_W_m),zero);
    const phasePad=64*Number.EPSILON*(1+Math.max(...cal.offset_rad.map(Math.abs)))*dc;
    const error=records.reduce((s,r)=>s+r[key].error_W_m,phasePad);
    const points=phaseCandidates(cross,cal).map(d=>({offset_rad:d,
      value_W_m:Math.max(0,dc+2*(cross[0]*Math.cos(d)+cross[1]*Math.sin(d)))}));
    points.sort((a,b)=>a.value_W_m-b.value_W_m);
    const extrema=[points[0],points.at(-1)];
    const range_W_m=[Math.max(0,extrema[0].value_W_m-error),extrema[1].value_W_m+error];
    if (!range_W_m.every(Number.isFinite)) throw new RangeError('unresolved integrated power');
    return {dc_W_m:dc,cross_W_m:cross,error_W_m:error,nominal_phase_extrema:extrema,range_W_m};
  }
  const selected=aggregate('selected'),rejected=aggregate('rejected');
  const total=records.reduce((s,r)=>s+r.pair_center_W_m,0);
  const balance_error_W_m=Math.abs(selected.dc_W_m+rejected.dc_W_m-total)+
    2*abs(add(selected.cross_W_m,rejected.cross_W_m));
  if (!Number.isFinite(balance_error_W_m)) throw new RangeError('unresolved analyzer balance');
  return {...info,status:'bounded',records,selected,rejected,nominal_pair_W_m:total,balance_error_W_m};
}

module.exports = function circuit(input) {
  if (input.band_readout!==undefined) {
    if (input.components!==undefined||input.links!==undefined||input.incident!==undefined||
        input.incident_coherence!==undefined||input.readout!==undefined||input.wavelength_nm!==undefined)
      throw new TypeError('supply complete circuit requests inside band_readout bins');
    return bandReadout(input.band_readout,circuit);
  }
  const {components,links:rawLinks,wavelength_nm,tolerance=1e-10}=input;
  if (!Number.isFinite(wavelength_nm) || wavelength_nm<=0 || !Array.isArray(components) ||
      !components.length || !Array.isArray(rawLinks) || !rawLinks.length ||
      !Number.isFinite(tolerance) || tolerance<0) throw new TypeError('need components, links and wavelength');
  if (input.power_operators!==undefined && typeof input.power_operators!=='boolean')
    throw new TypeError('power_operators must be boolean');
  const labels=[], planes=[], blocks=[];
  for (const c of components) {
    const n=c?.channels?.length;
    if (!named(c?.source) || !n || !vector(c.channels,n,named) ||
        !vector(c.reference_planes_nm,n,Number.isFinite) ||
        !vector(c.S,n,row => vector(row,n,complex)) || labels.length+n>64 ||
        (c.wavelength_nm!==undefined && c.wavelength_nm!==wavelength_nm))
      throw new TypeError('invalid power-wave component, wavelength or channel count');
    blocks.push(array(n,i => labels.length+i));
    labels.push(...c.channels);
    planes.push(...c.reference_planes_nm);
  }
  const N=labels.length;
  if (new Set(labels).size!==N) throw new TypeError('use globally distinct channel labels');
  const T=array(N,() => array(N,() => zero));
  blocks.forEach((indices,k) => indices.forEach((i,u) =>
    indices.forEach((j,v) => { T[i][j]=components[k].S[u][v]; })));

  const links=rawLinks.map(link=>sampledLink(link,wavelength_nm));
  const sampled=links.some(link=>link?.through_table!==undefined);
  if (sampled&&input.incident_coherence?.monitors!==undefined&&
      links.some(link=>link?.through_table&&link.interpolation.radius>0))
    throw new RangeError('monitor conditioning assumes fixed operators; resolve link uncertainty first');
  const inside=[], mate=[], factor=[];
  for (const link of links) {
    if (!named(link?.source) || !vector(link.channels,2,named) || !complex(link.through) ||
        abs(link.through)>1+16*Number.EPSILON ||
        (link.wavelength_nm!==undefined && link.wavelength_nm!==wavelength_nm))
      throw new TypeError('require a sourced reciprocal passive link at this wavelength');
    const [a,b]=link.channels.map(s => labels.indexOf(s));
    if (a<0 || b<0 || a===b || inside.includes(a) || inside.includes(b))
      throw new RangeError('unknown, repeated or self-paired channel');
    inside.push(a,b);
    mate.push(b,a);
    factor.push(link.through,link.through);
  }
  const outside=array(N,i => i).filter(i => !inside.includes(i));
  const m=outside.length, n=inside.length;
  const mixed=input.incident_coherence!==undefined;
  if (mixed&&input.incident!==undefined) throw new TypeError('choose incident or incident_coherence');
  const incident=input.incident ?? array(m,i => unit(i,0));
  if (!m || m>32 || !vector(incident,m,complex) || !Number.isFinite(power(incident)))
    throw new RangeError('need 1..32 exposed channels and finite incident waves');
  const channels=outside.map(i => labels[i]);
  const C=mate.map((j,i) => T[j].map(z => mul(factor[i],z)));
  const A=C.map((row,i) => inside.map((j,k) => sub(unit(i,k),row[j])));
  const B=C.map(row => outside.map(j => row[j]));
  const floor=64*n*Number.EPSILON*(1+inf(C));
  const info={method:'paired-power-wave-elimination',wavelength_nm,channels,
    reference_planes_nm:outside.map(i => planes[i]),internal_channels:inside.map(i => labels[i]),
    internal_planes_nm:inside.map(i => planes[i]),sources:components.map(c => c.source),links,
    resolution_floor:floor};
  const diagnostics=mixed?checkCoherence(input.incident_coherence,channels,info.reference_planes_nm,wavelength_nm):null;
  const solved=eliminate(A,B,floor);
  if (!solved || !(floor*inf(solved.inverse)<1))
    return {...info,status:'unresolved',S:null,condition_inf:null,internal:null,
      ...(mixed?{ensemble:{evidence:input.incident_coherence,...diagnostics}}:{})};
  const {response,inverse}=solved;
  const inverse_gain_inf=inf(inverse), condition_inf=inf(A)*inverse_gain_inf;
  const S=outside.map(i => outside.map((j,l) =>
    inside.reduce((s,k,t) => add(s,mul(T[i][k],response[t][l])),T[i][j])));
  const trials=channels.map((_,j) => ({incident:array(m,i => unit(i,j)),outgoing:S.map(row => row[j])}));
  const {passive,reciprocal,unitary,max_power_gain,unitarity_error,reciprocity_error}=
    multiport({channels,source:'circuit',wavelength_nm,trials,tolerance});

  // Rebuild every component wave from the solution. Evaluate link equations
  // independently of the elimination for basis columns and actual excitation.
  function evaluate(drive) {
    const a=array(N,() => zero);
    outside.forEach((j,k) => { a[j]=drive[k]; });
    apply(response,drive).forEach((z,k) => { a[inside[k]]=z; });
    const b=apply(T,a);
    const returned=mate.map((j,i) => mul(factor[i],b[j]));
    const error=norm(inside.map((j,i) => sub(a[j],returned[i])));
    const denominator=norm(inside.map(j => a[j]))+norm(returned);
    return {a,b,error,relative:denominator===0 ? 0 : error/denominator};
  }
  const drive=mixed?null:evaluate(incident);
  function driven() {
    const {a,b,error,relative}=drive;
    const outgoing=outside.map(j => b[j]);
    const internal=inside.map(j => ({channel:labels[j],incident:a[j],outgoing:b[j],
      incident_W_m:power([a[j]]),outgoing_W_m:power([b[j]])}));
    const component_deficits_W_m=blocks.map(ids => power(ids.map(i => a[i]))-power(ids.map(i => b[i])));
    const link_losses_W_m=links.map((link,i) =>
      (1-power([link.through]))*power([b[inside[2*i]],b[inside[2*i+1]]]));
    const balance_error_W_m=power(incident)-power(outgoing)-
      component_deficits_W_m.concat(link_losses_W_m).reduce((s,x) => s+x,0);
    if (![balance_error_W_m,error,relative].every(Number.isFinite))
      throw new RangeError('unresolved power or feedback residual');
    return {incident,outgoing,internal,component_deficits_W_m,link_losses_W_m,balance_error_W_m,
      feedback_residual:error,relative_residual:relative};
  }
  const basis=trials.map(t => evaluate(t.incident));
  const basis_residuals=basis.map(t => t.error);
  // For each location, pull its directional power difference back to
  // the external incident basis. Preserve cross terms between drives.
  function operators() {
    const gram=(ids,wave,i,j) => ids.reduce((sum,k) => {
      const [x,y]=basis[i][wave][k];
      return add(sum,mul([x,-y],basis[j][wave][k]));
    },zero);
    const matrix=f => array(m,i => array(m,j => f(i,j)));
    const deficit=ids => matrix((i,j) => sub(gram(ids,'a',i,j),gram(ids,'b',i,j)));
    const component_deficits=blocks.map(deficit);
    const link_losses=links.map((link,k) => {
      const ids=inside.slice(2*k,2*k+2);
      const weight=[1-power([link.through]),0];
      return matrix((i,j) => mul(weight,gram(ids,'b',i,j)));
    });
    // Check the matrix balance for every coherent input, including
    // off-diagonal terms that disappear under separate basis drives.
    const external_deficit=deficit(outside);
    const parts=component_deficits.concat(link_losses);
    const balance_error_inf=inf(matrix((i,j) => parts.reduce(
      (r,M) => sub(r,M[i][j]),external_deficit[i][j])));
    if (!Number.isFinite(balance_error_inf)) throw new RangeError('nonfinite power operators');
    return {component_deficits,link_losses,external_deficit,balance_error_inf};
  }
  const ops=(mixed||input.power_operators)?operators():null;
  if (![condition_inf,...basis_residuals].every(Number.isFinite))
    throw new RangeError('unresolved power or feedback residual');
  const uncertainty=sampled?linkBounds(links,inside,outside,T,inverse,basis,max_power_gain,
    labels,drive,input.incident_coherence):null;
  const analyzer=input.readout===undefined?null:readout(input.readout,channels,info.reference_planes_nm,
    S,incident,input.incident_coherence,links,uncertainty,T,inverse,inside,outside);
  return {...info,status:'solved',S,passive,reciprocal,unitary,max_power_gain,tolerance,
    unitarity_error,reciprocity_error,inverse_gain_inf,condition_inf,
    ...(mixed?{ensemble:ensemble(input.incident_coherence,diagnostics,ops,S)}:driven()),
    ...(sampled?{link_uncertainty:uncertainty}:{}),...(analyzer?{readout:analyzer}:{}),
    ...(input.power_operators ? {power_operators:ops} : {}),basis_residuals};
};
