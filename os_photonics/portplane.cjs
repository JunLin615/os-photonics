'use strict';
const tau=2*Math.PI, finite=Number.isFinite;
const pair=(a,f)=>Array.isArray(a)&&a.length===2&&a.every(f);
const matrix=a=>pair(a,row=>pair(row,z=>pair(z,finite)&&Math.hypot(...z)<=1e6));
const named=s=>typeof s==='string'&&s.trim().length>0;
const range=x=>[Math.min(...x),Math.max(...x)];
const box=P=>[0,1].map(i=>range(P.map(p=>p[i])));

// Clip a convex set against one half-plane. Retain line and point priors.
function clip(P,f) {
  const result=[];
  let a=P.at(-1);
  for (const b of P) {
    const x=f(a),y=f(b);
    if ((x<0&&y>0)||(x>0&&y<0))
      result.push(a.map((v,i)=>v+(b[i]-v)*(x/(x-y))));
    if (y>=0) result.push(b);
    a=b;
  }
  return result;
}


// For one wavelength, bound each one-way phase q_i by the lead
// calibration and any unwrapped reflection, and q_L+q_R by both
// transmissions. Each row shares the same two unknown phases.
const free=()=>[[-Infinity,Infinity],[-Infinity,Infinity],[-Infinity,Infinity]];
function project(P,lead,limits) {
  const [[l,h],[r,t],[a,b]]=limits;
  if (l>h||r>t||a>b) return [];
  // On each side of zero extension the lead endpoints are affine.
  // Nonempty intervals and intersection of their sum with [a,b]
  // are necessary and sufficient. Expand the max/min of the sum.
  const low=(i,p)=>lead(i,p)[0], high=(i,p)=>lead(i,p)[1];
  const conditions=[
    p=>high(0,p)-l,p=>h-low(0,p),p=>high(1,p)-r,p=>t-low(1,p),
    p=>high(0,p)+high(1,p)-a,p=>h+high(1,p)-a,p=>high(0,p)+t-a,
    p=>b-low(0,p)-low(1,p),p=>b-l-low(1,p),p=>b-low(0,p)-r
  ];
  if (h+t<a||l+r>b) return [];
  for (const f of conditions) {
    P=clip(P,f);
    if (!P.length) break;
  }
  return P;
}

function phases(p,lead,limits) {
  const [[l,h],[r,t],[a,b]]=limits;
  const [x,y]=lead(0,p),[u,v]=lead(1,p);
  const lo=Math.max(l,x),hi=Math.min(h,y),min=Math.max(r,u),max=Math.min(t,v);
  const sum=(Math.max(lo+min,a)+Math.min(hi+max,b))/2;
  const left=(Math.max(lo,sum-max)+Math.min(hi,sum-min))/2;
  return [Math.max(lo,Math.min(hi,left)),Math.max(min,Math.min(max,sum-left))];
}

module.exports=function portplane(input) {
  const {channels,source,propagation_source,reference_planes_nm:R,outward_sign:s,
    target_bounds_nm:B,fit,holdout=[],tolerance=1e-9,max_regions=128}=input;
  const coord=x=>finite(x)&&Math.abs(x)<=1e10;
  if (!pair(channels,named)||channels[0]===channels[1]||!named(source)||!named(propagation_source)||
      !pair(R,coord)||!pair(s,x=>Math.abs(x)===1&&finite(x))||
      !pair(B,b=>pair(b,coord)&&b[0]<=b[1])||!Array.isArray(fit)||fit.length<2||
      !Array.isArray(holdout)||fit.length+holdout.length>32||
      !finite(tolerance)||tolerance<0||!Number.isInteger(max_regions)||max_regions<1||max_regions>512)
    throw new RangeError('two labeled ports, provenance, plane priors, signs and 2..32 rows required');
  const seen=new Set();
  function constraints(rows) {
    const all=[];
    for (const row of rows) {
      const {wavelength_nm:w,beta_rad_m:beta,beta_error_rad_m:db=[0,0],reference_S:A,target_S:T,absolute_error=0}=row;
      if (!finite(w)||w<=0||seen.has(w)||!pair(beta,v=>finite(v)&&v>=1&&v<=1e11)||
          !pair(db,(x,i)=>finite(x)&&x>=0&&x<beta[i])||
          !matrix(A)||!matrix(T)||!finite(absolute_error)||absolute_error<0||
          !finite(absolute_error+tolerance))
        throw new RangeError('distinct positive wavelengths, positive beta with 0 <= beta_error_rad_m < beta, complex S and error required');
      seen.add(w);
      const calibrated=db.some(x=>x>0);
      const lead=(i,p)=>{
        const d=s[i]*(p[i]-R[i])*1e-9;
        return [beta[i]*d-db[i]*Math.abs(d),beta[i]*d+db[i]*Math.abs(d)];
      };
      for (let i=0;i<2;i++) for (let j=0;j<2;j++) {
        const a=A[i][j],b=T[i][j],u=Math.hypot(...a),v=Math.hypot(...b);
        const k=beta.map((x,l)=>x*1e-9*s[l]*(Number(l===i)+Number(l===j)));
        const phase=p=>k[0]*(p[0]-R[0])+k[1]*(p[1]-R[1]);
        const scale=k.reduce((z,x,l)=>z+Math.abs(x)*(1+db[l]/beta[l])*(Math.abs(R[l])+Math.max(...B[l].map(Math.abs))),0);
        if (scale>1e7) throw new RangeError('recenter coordinates or reduce phase range');
        const pad=64*Number.EPSILON*(1+scale);
        const e=absolute_error+tolerance+16*Number.EPSILON*Math.max(u,v),d=Math.abs(u-v);

        const center=Math.atan2(b[1],b[0])-Math.atan2(a[1],a[0]);
        const span=e>=u+v?Math.PI:d>e?null:2*Math.asin(Math.min(1,0.5*Math.sqrt((e-d)/u)*Math.sqrt((e+d)/v)))+pad;
        if (span!==null&&!finite(span)) throw new RangeError('unresolved amplitude scale');
        all.push({phase,lead,db,calibrated,center,span,wavelength_nm:w,entry:[i,j],a,b,e,pad,
          width:k.reduce((z,x,l)=>z+Math.abs(x)*(B[l][1]-B[l][0]),0)});
      }
    }
    return all.sort((a,b)=>Number(a.span!==null)-Number(b.span!==null)||a.width-b.width);
  }
  const training=constraints(fit),validation=constraints(holdout);
  const info={channels,source,propagation_source,reference_planes_nm:R,outward_sign:s,
    target_bounds_nm:B,tolerance,max_regions,method:'two-port-lossless-plane-strips'};
  const metadata=rows=>rows.map(({wavelength_nm,beta_rad_m,beta_error_rad_m=[0,0],absolute_error=0})=>
    ({wavelength_nm,beta_rad_m,beta_error_rad_m,absolute_error}));
  function solve(initial,edges,rows,checks,saved) {
    let sets=initial;
    const meta={rows:metadata(rows),constraints:edges.filter(e=>e.span===null||e.span<Math.PI).length};
    // Split only active sign changes in this stage. A holdout
    // calibration cannot partition or otherwise change the training fit.
    for (let i=0;i<2;i++) if (edges.some(e=>e.db[i]&&e.entry.includes(i)&&e.span!==null&&e.span<Math.PI)) {
      sets=sets.flatMap(set=>{
        const P=set.vertices_nm,[l,h]=range(P.map(p=>p[i]));
        if (l>=R[i]||h<=R[i]) return [set];
        return [-1,1].map(sign=>({...set,vertices_nm:clip(P,p=>sign*(p[i]-R[i]))}));
      });
      if (sets.length>max_regions) return {...meta,status:'unresolved',reason:'region_limit',regions:null};
    }
    for (const {phase,lead,calibrated,center,span,wavelength_nm,entry} of edges) {
      const next=[];
      if (span===null) return {...meta,status:'incompatible',reason:'magnitude',wavelength_nm,entry,regions:[]};
      if (span>=Math.PI) continue;
      for (const {vertices_nm:P,fit_index,limits} of sets) {
        const [i,j]=entry;
        const [lo,hi]=calibrated?range(P.flatMap(p=>lead(i,p).map((x,m)=>x+lead(j,p)[m]))):range(P.map(phase));
        const first=Math.ceil((lo-center-span)/tau),last=Math.floor((hi-center+span)/tau);
        if (last-first+1+next.length>max_regions)
          return {...meta,status:'unresolved',reason:'region_limit',wavelength_nm,entry,regions:null};
        for (let m=first;m<=last;m++) {
          const t=center+m*tau;
          if (!calibrated) {
            const Q=clip(clip(P,p=>phase(p)-(t-span)),p=>t+span-phase(p));
            if (Q.length) next.push({vertices_nm:Q,fit_index,limits});
            continue;
          }
          const bounds=(limits.get(wavelength_nm)??free()).slice();
          const k=i===j?i:2, divisor=i===j?2:1;
          const [l,h]=bounds[k];
          bounds[k]=[Math.max(l,(t-span)/divisor),Math.min(h,(t+span)/divisor)];
          const Q=project(P,lead,bounds);
          if (Q.length) next.push({vertices_nm:Q,fit_index,limits:new Map(limits).set(wavelength_nm,bounds)});
        }
      }
      if (!next.length) return {...meta,status:'incompatible',reason:'phase',wavelength_nm,entry,regions:[]};
      sets=next;
    }
    const regions=[];
    for (const {vertices_nm:P,fit_index,limits} of sets) {
      const p=[0,1].map(i=>P.reduce((sum,v)=>sum+v[i],0)/P.length);
      let max_residual=0;
      const byRow=new Map();
      for (const {phase,a,b,e,pad,calibrated,entry:[i,j],lead,wavelength_nm:w} of checks) {
        if (calibrated&&!byRow.has(w)) byRow.set(w,phases(p,lead,limits.get(w)??free()));
        const q=byRow.get(w);
        const t=q?q[i]+q[j]:phase(p),x=Math.cos(t),y=Math.sin(t);
        const r=Math.hypot(a[0]*x-a[1]*y-b[0],a[0]*y+a[1]*x-b[1]);
        if (r>e+4*pad*Math.hypot(...a))
          return {...meta,status:'unresolved',reason:'roundoff',regions:null};
        max_residual=Math.max(max_residual,r);
      }
      if (saved) saved.push(limits);
      const witness_phases=Array.from(byRow,([wavelength_nm,phase_rad])=>({wavelength_nm,phase_rad}));
      regions.push({...(byRow.size?{witness_phases}:{}),vertices_nm:P,bounds_nm:box(P),witness_nm:p,max_residual,
        ...(fit_index===undefined?{}:{fit_index})});
    }
    return {...meta,status:'compatible',regions};
  }
  const [[a,b],[c,d]]=B;
  const initial=[{vertices_nm:[[a,c],[b,c],[b,d],[a,d]],limits:new Map()}];
  const saved=[];
  const result=solve(initial,training,fit,training,saved);
  const validated=result.status==='compatible'&&holdout.length?
    solve(result.regions.map(({vertices_nm},fit_index)=>({vertices_nm,fit_index,limits:saved[fit_index]})),
      validation,holdout,training.concat(validation)):null;
  return {...info,fit:result,validated};
};
