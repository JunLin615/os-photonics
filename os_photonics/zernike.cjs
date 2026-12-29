'use strict';

const vector=v=>Array.isArray(v)&&v.length===3&&v.every(Number.isFinite);
const positive=x=>Number.isFinite(x)&&x>0;
const array=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const zeros=n=>Array(n).fill(0);

// R_n^m(r) = r^m P_((n-m)/2)^(0,m)(2r²-1). Use a Jacobi recurrence
// rather than alternating high-order factorial coefficients.
function zernike([n,m],r,phi) {
  const a=Math.abs(m), k=(n-a)/2, x=2*r*r-1;
  let prev=1, cur=((2+a)*x-a)/2;
  for (let j=2;j<=k;j++) {
    const t=2*j+a;
    const next=((t-1)*(t*(t-2)*x-a*a)*cur-2*(j-1)*(j+a-1)*t*prev)/
      (2*j*(j+a)*(t-2));
    prev=cur;
    cur=next;
  }
  const radial=r**a*(k?cur:1);
  const angle=m<0?Math.sin(a*phi):Math.cos(a*phi);
  return Math.sqrt((m===0?1:2)*(n+1))*radial*angle;
}

function tailNorm(column,start) {
  let v=0;
  for (let i=start;i<column.length;i++) v=Math.hypot(v,column[i]);
  return v;
}

// Column-pivoted Householder QR of the area-weighted design, stored
// by columns. The triangular factor and permutation are sufficient.
function leastSquares(cols,b,tol) {
  const n=cols.length, order=array(n,i=>i), pivots=[];
  for (let k=0;k<Math.min(n,b.length);k++) {
    let pivot=k, size=0;
    for (let j=k;j<n;j++) {
      const x=tailNorm(cols[j],k);
      if (x>size) { size=x; pivot=j; }
    }
    if (size<=Math.max(1,pivots[0]??size)*tol) break;
    pivots.push(size);
    [cols[pivot],cols[k]]=[cols[k],cols[pivot]];
    [order[pivot],order[k]]=[order[k],order[pivot]];
    const v=cols[k].slice(k);
    v[0]+=v[0]<0?-size:size;
    const length=tailNorm(v,0);
    for (let j=0;j<v.length;j++) v[j]/=length;
    const reflect=x=>{
      let s=0;
      for (let j=0;j<v.length;j++) s+=v[j]*x[k+j];
      for (let j=0;j<v.length;j++) x[k+j]-=2*s*v[j];
    };
    for (let j=k;j<n;j++) reflect(cols[j]);
    reflect(b);
  }
  const diagnostics={rank:pivots.length,pivot_order:order,pivots};
  if (pivots.length<n)
    return {...diagnostics,status:'rank_deficient',coefficients_m:null,condition_inf_R:null};

  function solve(rhs) {
    const x=zeros(n);
    for (let i=n-1;i>=0;i--) {
      let s=rhs[i];
      for (let j=i+1;j<n;j++) s-=cols[j][i]*x[j];
      x[i]=s/cols[i][i];
    }
    return x;
  }
  const x=solve(b), coefficients_m=zeros(n);
  const rowSums=zeros(n), inverseSums=zeros(n);
  for (let i=0;i<n;i++) {
    coefficients_m[order[i]]=x[i];
    for (let j=i;j<n;j++) rowSums[i]+=Math.abs(cols[j][i]);
    const column=solve(array(n,j=>Number(i===j)));
    for (let j=0;j<n;j++) inverseSums[j]+=Math.abs(column[j]);
  }
  const condition_inf_R=Math.max(...rowSums)*Math.max(...inverseSums);
  if (![...coefficients_m,condition_inf_R].every(Number.isFinite)) throw Error('unresolved fit');
  return {...diagnostics,status:'full_rank',coefficients_m,condition_inf_R};
}

module.exports=function decompose({frame,source,points_m,opd_m,area_m2,center_m,radius_m,
                                   inner_radius_m=0,mask,modes,rank_rtol=1e-10}) {
  if (frame!=='bench'||typeof source!=='string'||!source.trim()||!vector(center_m)||
      !positive(radius_m)||!Number.isFinite(inner_radius_m)||inner_radius_m<0||inner_radius_m>=radius_m)
    throw Error('expected bench source and valid circular reference aperture');
  if (!Array.isArray(modes)||!modes.length||!positive(rank_rtol)||rank_rtol>=1)
    throw Error('expected modes and 0 < rank_rtol < 1');
  const seen=new Set();
  for (const mode of modes) {
    if (!Array.isArray(mode)||mode.length!==2||!mode.every(Number.isInteger))
      throw Error('expected integer [n,m] modes');
    const [n,m]=mode, key=n+','+m;
    if (n<0||n>30||Math.abs(m)>n||(n-m)%2!==0||seen.has(key))
      throw Error('expected unique disk modes of radial order 0..30');
    seen.add(key);
  }
  const count=points_m?.length;
  if (!Array.isArray(points_m)||!count||![opd_m,area_m2].every(a=>Array.isArray(a)&&a.length===count)||
      (mask!==undefined&&(!Array.isArray(mask)||mask.length!==count)))
    throw Error('inconsistent sample arrays');
  const rows=[],used=[],sample_status=[];
  let aperture_area_m2=0,used_area_m2=0;
  for (let i=0;i<count;i++) {
    const p=points_m[i], value=opd_m[i], area=area_m2[i];
    if (!vector(p)||p[2]!==center_m[2]||!positive(area)||
        (mask!==undefined&&typeof mask[i]!=='boolean')||(value!==null&&!Number.isFinite(value)))
      throw Error('expected coplanar points, positive areas, boolean mask and finite or null OPD');
    const x=p[0]-center_m[0], y=p[1]-center_m[1], distance=Math.hypot(x,y);
    if (mask && !mask[i]) { sample_status.push('masked'); continue; }
    if (distance>radius_m||distance<inner_radius_m) { sample_status.push('outside'); continue; }
    aperture_area_m2+=area;
    if (value===null) { sample_status.push('missing'); continue; }
    used_area_m2+=area;
    sample_status.push('used');
    used.push(i);
    rows.push(modes.map(mode=>zernike(mode,distance/radius_m,Math.atan2(y,x))));
  }
  if (!Number.isFinite(aperture_area_m2)) throw Error('area overflow');
  const weights=used.map(i=>Math.sqrt(area_m2[i]/used_area_m2));
  const cols=modes.map((_,j)=>rows.map((row,i)=>row[j]*weights[i]));
  const fit=leastSquares(cols,used.map((index,i)=>opd_m[index]*weights[i]),rank_rtol);
  const fitted_m=Array(count).fill(null), residual_m=Array(count).fill(null);
  let residual_rms_m=null;
  if (fit.coefficients_m) {
    residual_rms_m=0;
    rows.forEach((row,i)=>{
      const index=used[i];
      fitted_m[index]=row.reduce((s,v,j)=>s+v*fit.coefficients_m[j],0);
      residual_m[index]=opd_m[index]-fitted_m[index];
      residual_rms_m=Math.hypot(residual_rms_m,residual_m[index]*weights[i]);
    });
    if (!Number.isFinite(residual_rms_m)) throw Error('unresolved residual');
  }
  return {frame,source,modes,rank_rtol,...fit,sample_status,used_count:used.length,
    aperture_area_m2,used_area_m2,coverage:aperture_area_m2?used_area_m2/aperture_area_m2:null,
    fitted_m,residual_m,residual_rms_m};
};
