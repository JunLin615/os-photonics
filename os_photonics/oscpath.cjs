"use strict"
const {indexAt}=require("./materials.cjs")
// Keep the complex susceptibility at every source wavelength unchanged.
// One more strength than real constraints gives a segment at full row rank.
module.exports=function path(index,probe_nm,layers,lines,run){
  const model=layers[index]?.n
  const n=2*lines.length
  if(!Number.isInteger(index)||model?.model!=="lorentz"||n>16||
    model.terms.length!==n+1||!Number.isFinite(probe_nm)||lines.some(r=>r.wavelength_nm===probe_nm))
    throw Error("Specify a Lorentz layer with 2L+1 terms and a distinct probe for L <= 8")
  indexAt(model,probe_nm)
  const rows=lines.flatMap(({wavelength_nm:w})=>[0,1].map(j=>
    model.terms.map(([,l,g])=>{
      const a=1-(l/w)**2,b=g*l/w
      return (j?b:a)/(a*a+b*b)
    })))
  const order=model.terms.map((_,i)=>i)
  for(const r of rows){
    const s=Math.max(...r.map(Math.abs))
    if(!(s>0&&Number.isFinite(s)))return {status:"unresolved"}
    r.forEach((v,j)=>r[j]=v/s)
  }
  let min_pivot=Infinity
  for(let k=0;k<n;k++){
    let u=k,v=k
    for(let i=k;i<n;i++)for(let j=k;j<=n;j++)
      if(Math.abs(rows[i][j])>Math.abs(rows[u][v])){u=i;v=j}
    const p=rows[u][v]
    min_pivot=Math.min(min_pivot,Math.abs(p))
    if(!(min_pivot>1e-9))return {status:"unresolved",min_pivot}
    ;[rows[k],rows[u]]=[rows[u],rows[k]]
    ;[order[k],order[v]]=[order[v],order[k]]
    for(const row of rows)[row[v],row[k]]=[row[k],row[v]]
    rows[k]=rows[k].map(x=>x/p)
    for(let i=0;i<n;i++)if(i!==k){
      const m=rows[i][k]
      rows[i]=rows[i].map((x,j)=>x-m*rows[k][j])
    }
  }
  const direction=[]
  order.forEach((j,i)=>direction[j]=i===n?1:-rows[i][n])
  let lo=-Infinity,hi=Infinity
  model.terms.forEach(([s],i)=>{
    const x=direction[i]
    if(x>0)lo=Math.max(lo,-s/x)
    if(x<0)hi=Math.min(hi,-s/x)
  })
  if(!Number.isFinite(hi-lo))return {status:"unresolved",min_pivot}
  function endpoint(t){
    const strengths=model.terms.map(([s],j)=>Math.max(0,s+t*direction[j]))
    const terms=model.terms.map(([,w,g],i)=>[strengths[i],w,g]).filter(([s])=>s>0)
    const sample={...model,terms}
    let error=0
    for(const {wavelength_nm:w} of lines){
      const a=indexAt(sample,w),b=indexAt(model,w)
      error=Math.max(error,Math.hypot(a[0]-b[0],a[1]-b[1]))
    }
    const result=run(layers.map((r,i)=>i===index?{...r,n:sample}:r))
    return {strengths,max_index_error:error,probe_index:indexAt(sample,probe_nm),
      dissipated_J:result.dissipated_J,initial_J:result.initial_J,final_J:result.final_J,
      deficit_J:result.deficit_J,closure_J:result.closure_J,status:result.status}
  }
  const ends=[endpoint(lo),endpoint(hi)]
  if(ends.some(e=>e.status!=="balanced"||!(e.max_index_error<1e-10)))
    return {status:"unresolved",min_pivot,ends}
  return {status:"model_segment",layer:index,probe_nm,min_pivot,ends,
    dissipated_J:ends.map(e=>e.dissipated_J).sort((a,b)=>a-b)}
}
