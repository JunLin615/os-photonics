'use strict';

const calibrate=require('./calibrate.cjs');
const keys=['n','k','thickness_nm'];
const dot=(x,y)=>x.reduce((v,a,i)=>v+a*y[i],0);
const array=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const parameters=x=>Object.fromEntries(keys.map((name,j)=>[name,x[j]]));
function product([a,b,c]) {
  return a.flatMap(x=>b.flatMap(y=>c.map(z=>[x,y,z])));
}

// One-sided Jacobi rotations of the three sensitivity columns. Rotate
// the identity in parallel to track the weakest parameter combination.
function singular(columns) {
  const n=columns.length;
  const basis=array(n,j=>array(n,i=>i===j?1:0));
  for (let sweep=0;sweep<32;sweep++) {
    let changed=false;
    for (let i=0;i<n;i++) for (let j=i+1;j<n;j++) {
      const a=dot(columns[i],columns[i]), b=dot(columns[j],columns[j]);
      const c=dot(columns[i],columns[j]);
      if (Math.abs(c)<=1e-14*Math.sqrt(a)*Math.sqrt(b)) continue;
      const tau=(b-a)/(2*c);
      const t=(tau<0?-1:1)/(Math.abs(tau)+Math.hypot(1,tau));
      const q=1/Math.hypot(1,t), s=t*q;
      for (const M of [columns,basis]) {
        const u=M[i], v=M[j];
        M[i]=u.map((x,l)=>q*x-s*v[l]);
        M[j]=v.map((x,l)=>s*u[l]+q*x);
      }
      changed=true;
    }
    if (!changed) break;
  }
  return columns.map((col,i)=>({value:Math.sqrt(dot(col,col)),vector:basis[i]}))
    .sort((a,b)=>b.value-a.value);
}

// The fit correlation matrix is validated by calibrate. Apply the same
// Cholesky whitening to finite differences of standardized predictions.
function conditioning(best,limits,fit,correlation,evaluate) {
  const axes=limits.map(([lo,hi],i)=>({lo,hi,i})).filter(x=>x.hi>x.lo);
  const rows=correlation?correlation.order.map(id=>fit.find(r=>r.id===id)):fit;
  const L=[];
  if (correlation) {
    for (let i=0;i<rows.length;i++) {
      L.push([]);
      for (let j=0;j<=i;j++) {
        let x=correlation.matrix[i][j];
        for (let m=0;m<j;m++) x-=L[i][m]*L[j][m];
        L[i][j]=i===j?Math.sqrt(x):x/L[j][j];
      }
    }
  }
  const columns=axes.map(({lo,hi,i})=>{
    const left=best.slice(),right=best.slice(),span=hi-lo;
    left[i]=Math.max(lo,best[i]-span*1e-5);
    right[i]=Math.min(hi,best[i]+span*1e-5);
    if (!(left[i]<right[i])) throw Error('unresolved sensitivity step');
    const results=evaluate([left,right]).scores.sort((x,y)=>x.index-y.index);
    const [a,b]=results.map(r=>new Map(r.residuals.map(v=>[v.id,v.predicted])));
    const col=rows.map(r=>(b.get(r.id)-a.get(r.id))/r.sigma*(span/(right[i]-left[i])));
    for (let j=0;j<L.length;j++) {
      for (let k=0;k<j;k++) col[j]-=L[j][k]*col[k];
      col[j]/=L[j][j];
    }
    if (!Number.isFinite(dot(col,col))) throw Error('unresolved sensitivity');
    return col;
  });
  const sv=singular(columns);
  const values=sv.map(s=>s.value);
  if (!values.every(Number.isFinite)) throw Error('nonfinite singular values');
  const rank=values.filter(v=>v>values[0]*1e-8).length;
  return {axes:axes.map(a=>keys[a.i]),span:axes.map(a=>a.hi-a.lo),
    singular_values:values,rank,
    condition_number:rank===axes.length && rank?values[0]/values.at(-1):null,
    weakest_direction:sv.at(-1)?.vector??null,
    on_boundary:axes.filter(a=>best[a.i]===a.lo||best[a.i]===a.hi).map(a=>keys[a.i])};
}

module.exports=function inverse({stack,layer,grid,observations,delta_chi2,probes=[],
                                 process=[],correlations={},specimens,refinement_steps=4,starts=3}) {
  if (!Array.isArray(stack?.layers)||!Number.isInteger(layer)||layer<0||layer>=stack.layers.length)
    throw Error('expected zero-based target layer');
  if (!Number.isSafeInteger(refinement_steps)||refinement_steps<0||
      !Number.isSafeInteger(starts)||starts<1) throw Error('invalid refinement settings');
  const axes=keys.map((name,i)=>{
    const a=grid?.[name];
    if (!Array.isArray(a)||!a.length||!a.every((x,j)=>Number.isFinite(x)&&
        (i===0?x>0:x>=0)&&(!j||x>a[j-1]))) throw Error('expected increasing physical grid for '+name);
    return a;
  });
  const design=([n,k,thickness_nm])=>({...stack,layers:stack.layers.map((l,i)=>
    i===layer?{...l,n:[n,k],thickness_nm}:l)});
  if (!Array.isArray(observations)||!Array.isArray(process))
    throw Error('expected observations and process arrays');
  const fit=observations.filter(row=>row.split==='fit');
  const evaluate=points=>calibrate({candidates:points.map(design),observations:fit,specimens,
    correlations:{fit:correlations.fit},process,delta_chi2});
  const initial=product(axes);
  const scan=evaluate(initial);
  const limits=axes.map(a=>[a[0],a.at(-1)]);
  if (process.length) {
    limits[2][0]=Math.max(limits[2][0],process[layer].min_nm);
    limits[2][1]=Math.min(limits[2][1],process[layer].max_nm);
  }
  const seen=new Map();
  function register(points,scores) {
    return scores.map(({index,fit_chi2})=>{
      if (!Number.isFinite(fit_chi2)) throw Error('nonfinite fit score');
      const x=points[index], key=JSON.stringify(x);
      if (!seen.has(key)) seen.set(key,{x,fit_chi2});
      return seen.get(key);
    });
  }
  const seeds=register(initial,scan.scores).slice(0,starts);
  const traces=seeds.map(seed=>{
    let current=seed;
    const steps=seed.x.map((x,j)=>{
      const a=axes[j], i=a.indexOf(x);
      return Math.max(x-(a[i-1]??x),(a[i+1]??x)-x);
    });
    const trace=[];
    for (let level=0;level<=refinement_steps;level++) {
      trace.push({...parameters(current.x),fit_chi2:current.fit_chi2});
      if (level===refinement_steps) break;
      const neighbors=product(current.x.map((x,j)=>{
        const step=steps[j]/2**(level+1), [lo,hi]=limits[j];
        return [...new Set([x,Math.max(lo,x-step),Math.min(hi,x+step)])];
      }));
      const fresh=neighbors.filter(x=>!seen.has(JSON.stringify(x)));
      if (fresh.length) register(fresh,evaluate(fresh).scores);
      for (const x of neighbors) {
        const candidate=seen.get(JSON.stringify(x));
        if (candidate.fit_chi2<current.fit_chi2) current=candidate;
      }
    }
    return trace;
  });

  const ranked=[...seen.values()].sort((a,b)=>a.fit_chi2-b.fit_chi2);
  const accepted=ranked.filter(v=>v.fit_chi2<=ranked[0].fit_chi2+delta_chi2);
  // Only after selection may holdout data and prospective probes enter.
  const report=calibrate({candidates:accepted.map(v=>design(v.x)),observations,
    delta_chi2,probes,process,correlations,specimens});
  const retained=report.scores.map(({index,...score})=>({...parameters(accepted[index].x),...score}));
  const ranges=Object.fromEntries(keys.map((key,j)=>{
    let min=Infinity,max=-Infinity;
    for (const {x} of accepted) { min=Math.min(min,x[j]); max=Math.max(max,x[j]); }
    return [key,{min,max,span:max-min}];
  }));
  return {...(specimens ? {specimens,observation_specimens:report.observation_specimens,
    probe_specimens:report.probe_specimens} : {}),best:retained[0],retained,ranges,predictions:report.predictions,traces,
    evaluated:seen.size,rejected_grid:scan.rejected.map(r=>({...parameters(initial[r.index]),violations:r.violations})),
    conditioning:conditioning(ranked[0].x,limits,fit,correlations.fit,evaluate)};
};
