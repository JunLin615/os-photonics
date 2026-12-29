'use strict';
const {indexAt}=require('./materials.cjs');
const j=2.404825557695773,tau=2*Math.PI;
const positive=x=>Number.isFinite(x)&&x>0;
const range=r=>Array.isArray(r)&&r.length===2&&r.every(positive)&&r[1]>=r[0];
const within=(r,v)=>r[0]<=v&&v<=r[1];

module.exports=function fiberband(input) {
  const {source,wavelength_nm:L,temperature_K:T,valid_nm,valid_K,reference_K:T0,
    n_core,n_clad,dn_core_dK:dn,dn_clad_dK:dm,expansion_per_K:alpha,radius_nm:a,
    radius_error_nm:da=0,core_index_error:en=0,clad_index_error:em=0,
    resolution_nm:resolution=0.01}=input;
  if (typeof source!=='string'||!source.trim()||![L,T,valid_nm,valid_K].every(range)||
      !L.every(x=>within(valid_nm,x))||![...T,T0].every(x=>within(valid_K,x))||
      ![dn,dm,alpha,a,T0].every(Number.isFinite)||!positive(resolution)||
      ![da,en,em].every(x=>Number.isFinite(x)&&x>=0)||!(a>da))
    throw new RangeError('need source, valid nm and K intervals, linear coefficients and positive radius');
  const knots=new Set(L);
  for (const spec of [n_core,n_clad]) {
    if (spec?.model||spec?.samples?.length>256)
      throw new RangeError('use lossless constants or piecewise linear tables up to 256 rows');
    if (spec?.samples) for (const [x] of spec.samples) if (within(L,x)) knots.add(x);
  }
  const grid=[...knots].sort((a,b)=>a-b);
  const data=grid.map(lambda=>{
    const [n,k]=indexAt(n_core,lambda),[m,h]=indexAt(n_clad,lambda);
    if (k!==0||h!==0) throw new RangeError('lossy material in operating interval');
    return {lambda,n,m};
  });
  let guard=1e-12;
  function geometry(p,t,sign) {
    const d=t-T0;
    const radius_nm=(a+sign*da)*(1+alpha*d);
    const n=p.n+dn*d+sign*en,m=p.m+dm*d-sign*em;
    const V=tau*radius_nm*Math.sqrt((n-m)*(n+m))/p.lambda;
    if (![V,radius_nm,m].every(positive)||!(n>m))
      throw new RangeError('need positive contrast and radius for the full uncertainty box');
    return {temperature_K:t,wavelength_nm:p.lambda,radius_nm,n_core:n,n_clad:m,V};
  }
  // At a fixed sign the shared temperature is the only remaining nuisance
  // parameter. All three factors must remain positive throughout the box.
  for (const p of data) for (const t of T) for (const s of [-1,1]) {
    const v=geometry(p,t,s);
    const condition=(Math.abs(p.n)+Math.abs(p.m)+(Math.abs(dn)+Math.abs(dm))*Math.abs(t-T0)+en+em)/
      (v.n_core-v.n_clad)+Math.abs(alpha*(t-T0))/(1+alpha*(t-T0));
    guard=Math.max(guard,128*Number.EPSILON*j*condition);
  }
  if (!positive(guard)) throw new RangeError('unresolved contrast or expansion');

  // For D=(n-m)/lambda and S=(n+m)/lambda, the squared V is
  // (tau*a)^2 D*S. Combine D(left/right) and S(left/right) at the SAME
  // temperature for an upper enclosure across a dispersion segment.
  function bound(p,q,t,s) {
    const u=geometry(p,t,s),v=geometry(q,t,s);
    return tau*u.radius_nm*Math.sqrt((u.n_core-u.n_clad)/p.lambda*(v.n_core+v.n_clad)/q.lambda);
  }
  function peak(p,q) {
    function slope(t) {
      const u=geometry(p,t,1),v=geometry(q,t,1);
      return 2*alpha/(1+alpha*(t-T0))+(dn-dm)/(u.n_core-u.n_clad)+(dn+dm)/(v.n_core+v.n_clad);
    }
    let [lo,hi]=T;
    if (slope(lo)<=0) hi=lo;
    else if (slope(hi)>=0) lo=hi;
    else for (let i=0;i<56;i++) {
      const mid=(lo+hi)/2;
      if (slope(mid)>0) lo=mid;
      else hi=mid;
    }
    // Enclose the remaining temperature bracket by bounding the
    // three positive affine factors separately, even after bisection.
    const ends=[lo,hi];
    const R=Math.max(...ends.map(t=>geometry(p,t,1).radius_nm));
    const D=Math.max(...ends.map(t=>{
      const v=geometry(p,t,1);
      return (v.n_core-v.n_clad)/p.lambda;
    }));
    const S=Math.max(...ends.map(t=>{
      const v=geometry(q,t,1);
      return (v.n_core+v.n_clad)/q.lambda;
    }));
    return {t:(lo+hi)/2,value:tau*R*Math.sqrt(D*S)};
  }
  function upper(edges,t,s) {
    return Math.max(...edges.flatMap(p=>edges.map(q=>bound(p,q,t,s))));
  }
  function middle(p,q) {
    return {lambda:(p.lambda+q.lambda)/2,n:(p.n+q.n)/2,m:(p.m+q.m)/2};
  }
  const bands=[];
  let cells=0;
  function visit(p,q) {
    const edges=[p,q],mid=middle(p,q);
    const min=Math.min(...T.flatMap(t=>edges.map(x=>geometry(x,t,-1).V)));
    const max=Math.max(...edges.flatMap(x=>edges.map(y=>peak(x,y).value)));
    if (![min,max].every(positive)) throw new RangeError('unresolved V bounds');
    let status;
    if (max<j-guard) status='single_mode';
    else if (min>j+guard) status='higher_modes';
    else {
      // Two fixed admissible scenarios on opposite sides for EVERY
      // wavelength in this cell prove a genuine ambiguity.
      const t=peak(mid,mid).t;
      const low=Math.min(...T.map(temp=>upper(edges,temp,-1)));
      const high=Math.min(...edges.map(x=>geometry(x,t,1).V));
      if (low<j-guard&&high>j+guard) status='mixed';
      else if (max-min<=guard) status='unresolved';
      else if (q.lambda-p.lambda>resolution && mid.lambda>p.lambda && mid.lambda<q.lambda) {
        if (++cells>4096) throw new RangeError('too many interval splits, increase resolution_nm');
        visit(p,mid);visit(mid,q);
        return;
      } else status='unresolved';
    }
    const prev=bands.at(-1);
    if (prev?.status===status) {
      prev.wavelength_nm[1]=q.lambda;
      prev.V_bounds[0]=Math.min(prev.V_bounds[0],min);
      prev.V_bounds[1]=Math.max(prev.V_bounds[1],max);
    } else bands.push({status,wavelength_nm:[p.lambda,q.lambda],V_bounds:[min,max]});
  }
  if (data.length===1) visit(data[0],data[0]);
  for (let i=1;i<data.length;i++) visit(data[i-1],data[i]);
  for (const row of bands) {
    const lambda=(row.wavelength_nm[0]+row.wavelength_nm[1])/2;
    const p={lambda,n:indexAt(n_core,lambda)[0],m:indexAt(n_clad,lambda)[0]};
    const pair=T.map(t=>geometry(p,t,-1));
    row.midpoint_min=pair[0].V<pair[1].V?pair[0]:pair[1];
    row.midpoint_max=geometry(p,peak(p,p).t,1);
  }
  return {method:'circular-step-index-cutoff-band',source,inputs:input,cutoff_V:j,
    numerical_guard_V:guard,resolution_nm:resolution,splits:cells,bands};
};
