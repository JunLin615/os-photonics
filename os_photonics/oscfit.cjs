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
  max_fit_z,max_holdout_z,search,observable="index"}) {
  check([source,material_id].every(v=>typeof v==='string' && v.trim()) &&
    ['synthetic','measured'].includes(kind) && positive(epsilon_inf) &&
    [max_fit_z,max_holdout_z].every(positive),'Expected material provenance and positive limits')
  check(Array.isArray(lines) && lines.length>=1 && lines.length<=8 &&
    lines.every(({resonance_nm,gamma_over_omega0})=>positive(resonance_nm) && positive(gamma_over_omega0)),
    'Specify 1 to 8 positive Lorentz line positions and damping ratios')
  if(observable==='projected_epsilon') {
    check(search===undefined,'Use fixed oriented resonances')
    return directional({source,kind,material_id,epsilon_inf,lines,observations,
      max_fit_z,max_holdout_z,observable})
  }
  check(observable==='index'&&lines.every(line=>line.axis===undefined),'Specify the spectral observable')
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
  return nonnegative(columns,rhs)
}

function nonnegative(columns,rhs) {
  const full=leastSquares(columns,rhs,columns.map((_,i)=>i))
  if (!full) return null
  let best
  for (let mask=0;mask<2**columns.length;mask++) {
    const selected=columns.flatMap((_,i)=>mask&(1<<i)?[i]:[])
    const solution=leastSquares(columns,rhs,selected)
    if (solution?.strength && (!best || solution.chi2<best.chi2)) best=solution
  }
  check(best && Number.isFinite(best.chi2),'Unresolved weighted fit')
  const residual=rhs.map((v,i)=>v-columns.reduce((s,c,j)=>s+c[i]*best.strength[j],0))
  return {best,full,residual}
}

function directional({source,kind,material_id,epsilon_inf,lines,observations,
                      max_fit_z,max_holdout_z,observable}) {
  const unit=v=>{
    check(Array.isArray(v)&&v.length===3&&v.every(Number.isFinite)&&positive(Math.hypot(...v)),
      'Expected nonzero real laboratory axis')
    return v.map(x=>x/Math.hypot(...v))
  }
  const axes=lines.map(line=>unit(line.axis))
  const pair=v=>Array.isArray(v)&&v.length===2&&v.every(Number.isFinite)
  check(Array.isArray(observations)&&observations.length<=512&&observations.every(r=>
    positive(r.wavelength_nm)&&pair(r.epsilon)&&pair(r.sigma)&&r.sigma.every(positive)&&
    ['fit','holdout'].includes(r.split)),'Expected directional complex permittivity samples')
  const fit=observations.filter(r=>r.split==='fit')
  const spectral=fit.map(r=>r.wavelength_nm)
  const valid_nm=[Math.min(...spectral),Math.max(...spectral)]
  check(valid_nm[0]<valid_nm[1]&&fit.length<observations.length&&fit.length*2>=lines.length&&
    observations.every(r=>r.wavelength_nm>=valid_nm[0]&&r.wavelength_nm<=valid_nm[1]),
    'Separate calibration and in-range holdout rows required')
  const {lorentzTerm}=require('./materials.cjs')
  const rows=observations.map(({wavelength_nm:w,projection,field_axis,split,epsilon,sigma})=>{
    const u=unit(projection),v=field_axis===undefined?u:unit(field_axis)
    const background=field_axis===undefined?epsilon_inf:epsilon_inf*dot(u,v)
    const basis=lines.map(({resonance_nm:r,gamma_over_omega0:g},j)=>
      lorentzTerm([1,r,g],w).map(z=>z*dot(u,axes[j])*dot(v,axes[j])))
    return {wavelength_nm:w,projection:u,field_axis:v,background,split,epsilon,sigma,basis}
  })
  const columns=lines.map(()=>[]),rhs=[]
  for(const {split,epsilon,sigma,basis,background} of rows) if(split==='fit') {
    rhs.push((epsilon[0]-background)/sigma[0],epsilon[1]/sigma[1])
    basis.forEach(([x,y],j)=>columns[j].push(x/sigma[0],y/sigma[1]))
  }
  const result=nonnegative(columns,rhs)
  const meta={source,kind,material_id,valid_nm,epsilon_inf,lines,observable,
    ...(lines.length===2?{component_bounds:twoLineBounds(rows,max_fit_z)}:{})}
  if(!result)return {...meta,status:'unresolved_basis',material:null}
  const {best,full}=result
  const residuals=rows.map(({basis,epsilon,sigma,background,...row})=>{
    const predicted=[0,1].map(k=>basis.reduce((s,v,j)=>s+v[k]*best.strength[j],k?0:background))
    const z=predicted.map((v,k)=>(v-epsilon[k])/sigma[k])
    check(z.every(Number.isFinite),'Unresolved directional prediction')
    return {...row,predicted,z}
  })
  const worst=key=>Math.max(...residuals.filter(r=>r.split===key).flatMap(r=>r.z.map(Math.abs)))
  const fit_z=worst('fit'),holdout_z=worst('holdout')
  const terms=lines.flatMap((line,j)=>best.strength[j]>0?
    [{axis:axes[j],term:[best.strength[j],line.resonance_nm,line.gamma_over_omega0]}]:[])
  const status=fit_z>max_fit_z?'fit_mismatch':holdout_z>max_holdout_z?'holdout_mismatch':
    terms.length?'accepted':'no_active_resonance'
  return {...meta,status,fit_z,holdout_z,strengths:best.strength,chi2:best.chi2,
    min_relative_pivot:full.independence,residuals,material:status==='accepted'?
      {source,source_kind:kind,material_id,kind:'fitted',epsilon_inf,valid_nm,terms}:null}
}

// Fit-only polygon. Positive imaginary susceptibility bounds each
// observed strength without an arbitrary upper prior.
function twoLineBounds(rows,limit) {
  const cuts=[],top=[Infinity,Infinity]
  const unresolved={status:'unresolved'}
  for(const {split,basis,sigma,epsilon,background} of rows) if(split==='fit') {
    for(const k of [0,1]) {
      const a=basis[0][k],b=basis[1][k],target=epsilon[k]-(k?0:background),tol=limit*sigma[k]
      const upper=target+tol,lower=target-tol
      if(![a,b,lower,upper].every(Number.isFinite)||!(tol>0))return unresolved
      cuts.push([a,b,upper],[-a,-b,-lower])
      // Signed cross projections can have negative imaginary parts.
      // Only a nonnegative normal caps strengths using passivity.
      for(const [x,y,h] of [[a,b,upper],[-a,-b,-lower]]) {
        if(x<0||y<0)continue
        if(h<0)return {status:'incompatible'}
        if(x>0)top[0]=Math.min(top[0],h/x)
        if(y>0)top[1]=Math.min(top[1],h/y)
      }
    }
  }
  if(!top.every(Number.isFinite))return unresolved
  let vertices=[[0,0],[top[0],0],top,[0,top[1]]]
  for(const [a,b,c] of cuts) {
    const next=[]
    const gap=([x,y])=>a*x+b*y-c
    for(let j=0;j<vertices.length;j++) {
      const u=vertices[j],v=vertices[(j+1)%vertices.length],l=gap(u),r=gap(v)
      if(!Number.isFinite(l)||!Number.isFinite(r))return unresolved
      if(l<=0)next.push(u)
      if((l<0&&r>0)||(l>0&&r<0)) {
        const t=l/(l-r)
        next.push(u.map((z,i)=>(1-t)*z+t*v[i]))
      }
    }
    if(!next.length)return unresolved
    vertices=next
  }
  if(vertices.some(([x,y])=>cuts.some(([a,b,c])=>
      !(a*x+b*y-c<=1e-12*(1+Math.abs(c)+Math.abs(a*x)+Math.abs(b*y))))))return unresolved
  const span=f=>{
    const values=vertices.map(f)
    const range=[Math.min(...values),Math.max(...values)]
    check(range.every(Number.isFinite),'Unresolved directional interval')
    return {range,strengths:range.map(z=>vertices[values.indexOf(z)])}
  }
  const holdout=rows.filter(r=>r.split==='holdout').map(({basis,projection,wavelength_nm,field_axis,background})=>({
    wavelength_nm,projection,field_axis,components:[0,1].map(k=>span(([x,y])=>
      (k?0:background)+x*basis[0][k]+y*basis[1][k]))
  }))
  return {status:'bounded',strength:[span(v=>v[0]),span(v=>v[1])],holdout}
}
