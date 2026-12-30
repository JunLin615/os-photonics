"use strict"
// Project a hard n,k box onto a strength segment. Permittivity is affine.
// Never interpolate the refractive indices themselves.
module.exports=function observation(reading,ends){
  const {source,kind,n,k}=reading??{}
  const valid=r=>Array.isArray(r)&&r.length===2&&r.every(Number.isFinite)&&0<=r[0]&&r[0]<=r[1]
  if(typeof source!=="string"||!source.trim()||!["synthetic","measured","calculated"].includes(kind)||
    (n===undefined&&k===undefined)||(n!==undefined&&!valid(n))||(k!==undefined&&!valid(k))||
    Object.keys(reading).some(x=>!["source","kind","n","k"].includes(x)))
    throw Error("Supply sourced hard n and/or k bounds at probe_nm")
  const eps=ends.map(({probe_index:[u,v]})=>[u*u-v*v,2*u*v])
  const [[a,b],[c,d]]=eps
  const cuts=[0,1],tests=[]
  for(const [range,sign] of [[n,1],[k,-1]])if(range)range.forEach((v,i)=>{
    if(v===0&&i===0)return
    const q=4*v*v,A=(d-b)**2,B=2*b*(d-b)+sign*q*(c-a),C=b*b+q*(sign*a-v*v)
    // Outward padding in squared-permittivity units. Keep a contact
    // or a very shallow extremum even at a zero-width reading.
    const pad=256*Number.EPSILON*(1+A+b*b+d*d+q*(v*v+Math.abs(a)+Math.abs(c)))
    const s=i?-1:1,D=C+s*pad
    if(![A,B,D,pad].every(Number.isFinite))throw Error("Unresolved optical scale")
    tests.push(t=>s*((A*t+B)*t+D)>=-pad/2)
    function cut(t){if(0<t&&t<1)cuts.push(t)}
    if(A===0){
      if(B!==0)cut(-D/B)
    }else{
      const disc=B*B-4*A*D
      if(!Number.isFinite(disc))throw Error("Unresolved discriminant")
      if(disc>=0){
        const p=-.5*(B+(B<0?-1:1)*Math.sqrt(disc))
        cut(p/A)
        if(p!==0)cut(D/p)
      }
    }
  })
  cuts.sort((x,y)=>x-y)
  const intervals=[]
  function keep(x,y){
    if(!tests.every(f=>f((x+y)/2)))return
    if(intervals.length&&intervals.at(-1)[1]===x)intervals.at(-1)[1]=y
    else intervals.push([x,y])
  }
  for(let i=0;i<cuts.length;i++){
    keep(cuts[i],cuts[i])
    if(i+1<cuts.length)keep(cuts[i],cuts[i+1])
  }
  return {source,kind,status:intervals.length?"outer_only":"excluded",regions:intervals.map(mix=>{
    const [u,v]=ends.map(e=>e.dissipated_J)
    return {mix,dissipated_J:mix.map(t=>u*(1-t)+v*t).sort((x,y)=>x-y)}
  })}
}
