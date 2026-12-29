'use strict'
const indexAt=require('./materials.cjs').indexAt
const dot=(a,b)=>a.reduce((v,x,j)=>v+x*b[j],0)
const positive=x=>Number.isFinite(x) && x>0
const check=(x,m)=>{ if (!x) throw new RangeError(m) }

// Reorthogonalized thin QR of the weighted basis on one active set.
// Only a small fixed library of lines is supported. Every face of the
// positive cone is considered, including the empty active set.
function leastSquares(columns,rhs,selected) {
  const Q=[],R=[],v=[]
  let independence=1
  for (const j of selected) {
    const a=columns[j].slice(), row=Q.map(()=>0)
    const norm=Math.sqrt(dot(a,a))
    for (let pass=0;pass<2;pass++) Q.forEach((q,i)=>{
      const f=dot(q,a)
      row[i]+=f
      for (let k=0;k<a.length;k++) a[k]-=q[k]*f
    })
    const diag=Math.sqrt(dot(a,a))
    independence=Math.min(independence,diag/norm)
    if (!(independence>1e-9)) return null
    const q=a.map(x=>x/diag)
    Q.push(q)
    R.push([...row,diag])
    v.push(dot(q,rhs))
  }
  const strength=columns.map(()=>0)
  for (let i=selected.length-1;i>=0;i--) {
    let x=v[i]
    for (let j=i+1;j<selected.length;j++) x-=strength[selected[j]]*R[j][i]
    strength[selected[i]]=x/R[i][i]
  }
  if (!strength.every(x=>x>=0 && Number.isFinite(x))) return {independence}
  const chi2=rhs.reduce((s,y,i)=>s+(y-selected.reduce((z,j)=>z+columns[j][i]*strength[j],0))**2,0)
  return {strength,chi2,independence}
}

module.exports=function oscfit({source,kind,material_id,epsilon_inf,lines,observations,
  max_fit_z,max_holdout_z,search}) {
  check([source,material_id].every(v=>typeof v==='string' && v.trim()) &&
    ['synthetic','measured'].includes(kind) && positive(epsilon_inf) &&
    [max_fit_z,max_holdout_z].every(positive),'Expected material provenance and positive limits')
  check(Array.isArray(lines) && lines.length>=1 && lines.length<=8 &&
    lines.every(({resonance_nm,gamma_over_omega0})=>positive(resonance_nm) && positive(gamma_over_omega0)),
    'Specify 1 to 8 positive Lorentz line positions and damping ratios')
  check(Array.isArray(observations) && observations.length<=512 &&
    observations.every(r=>positive(r.wavelength_nm) && positive(r.n) &&
      Number.isFinite(r.k) && r.k>=0 && positive(r.sigma_n) && positive(r.sigma_k) &&
      ['fit','holdout'].includes(r.split)) &&
    new Set(observations.map(r=>r.wavelength_nm)).size===observations.length,
    'Expected distinct wavelength rows with n,k and positive uncertainties')
  const fit=observations.filter(r=>r.split==='fit')
  check(fit.length>=2 && 2*fit.length>=lines.length && fit.length<observations.length,
    'Separate fit and validation data required')
  const axis=fit.map(r=>r.wavelength_nm)
  const valid_nm=[Math.min(...axis),Math.max(...axis)]
  check(observations.every(r=>r.wavelength_nm>=valid_nm[0] && r.wavelength_nm<=valid_nm[1]),
    'Validation must stay inside the fit domain')
  const result=search===undefined?profile(lines,epsilon_inf,fit):
    require('./varpro.cjs')(profile,search,lines,epsilon_inf,fit)
  if (!result) return {source,kind,material_id,valid_nm,lines,epsilon_inf,status:'unresolved_basis',material:null}
  const {best,full}=result
  if (result.search) {
    lines=result.lines
    epsilon_inf=result.epsilon_inf
  }
  const meta={source,kind,material_id,valid_nm,lines,epsilon_inf,
    ...(result.search?{search:result.search}:{})}
  const terms=best.strength.flatMap((f,i)=>f>0?
    [[f,lines[i].resonance_nm,lines[i].gamma_over_omega0]]:[])
  const candidate=terms.length ? {model:'lorentz',terms,source,epsilon_inf,valid_nm} :
    {source,samples:valid_nm.map(w=>[w,Math.sqrt(epsilon_inf),0])}
  const residuals=observations.map(row=>{
    const {wavelength_nm:w,split}=row
    const [n,k]=indexAt(candidate,w)
    const z_n=(n-row.n)/row.sigma_n,z_k=(k-row.k)/row.sigma_k
    check([z_n,z_k].every(Number.isFinite),'Nonfinite index residual')
    return {wavelength_nm:w,split,n,k,z_n,z_k}
  })
  const worst=split=>Math.max(...residuals.filter(r=>r.split===split)
    .flatMap(r=>[Math.abs(r.z_n),Math.abs(r.z_k)]))
  const fit_z=worst('fit'),holdout_z=worst('holdout')
  const status=fit_z>max_fit_z?'fit_mismatch':holdout_z>max_holdout_z?'holdout_mismatch':'accepted'
  return {...meta,status,strengths:best.strength,linearized_chi2:best.chi2,
    min_relative_pivot:full.independence,fit_z,holdout_z,residuals,
    material:status==='accepted'?{...candidate,kind:'fitted',source_kind:kind,material_id}:null}
}

function profile(lines,epsilon_inf,fit) {
  const columns=lines.map(()=>[]), rhs=[]
  for (const {n,k,wavelength_nm:w,sigma_n,sigma_k} of fit) {
    // Map a permittivity residual through the inverse local Jacobian
    // d(n+ik)=d epsilon / (2(n+ik)), then apply n,k uncertainties.
    const den=2*(n*n+k*k)
    const whiten=(x,y)=>[(n*x+k*y)/(den*sigma_n),(n*y-k*x)/(den*sigma_k)]
    rhs.push(...whiten(n*n-k*k-epsilon_inf,2*n*k))
    lines.forEach(({resonance_nm:r,gamma_over_omega0:g},j)=>{
      const a=1-(r/w)**2,b=g*r/w,z=a*a+b*b
      columns[j].push(...whiten(a/z,b/z))
    })
  }
  const full=leastSquares(columns,rhs,lines.map((_,i)=>i))
  if (!full) return null
  let best
  for (let mask=0;mask<2**lines.length;mask++) {
    const selected=lines.flatMap((_,i)=>mask&(1<<i)?[i]:[])
    const solution=leastSquares(columns,rhs,selected)
    if (solution?.strength && (!best || solution.chi2<best.chi2)) best=solution
  }
  check(best && Number.isFinite(best.chi2),'Unresolved weighted fit')
  const residual=rhs.map((v,i)=>v-columns.reduce((s,c,j)=>s+c[i]*best.strength[j],0))
  return {best,full,residual}
}
