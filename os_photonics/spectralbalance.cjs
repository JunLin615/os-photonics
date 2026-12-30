"use strict"
const {profile}=require("./slitbound.cjs")
const label=s=>typeof s==="string"&&s.trim()
module.exports=function balance({source,kind,specimen,instrument,angle_deg,polarization,
  collection,target,readings,sweeps=4}){
  if(![source,specimen,instrument].every(label)||!["synthetic","calculated","measured"].includes(kind)||
    !Number.isFinite(angle_deg)||Math.abs(angle_deg)>=90||!["s","p","unpolarized"].includes(polarization)||
    !["complete","partial"].includes(collection)||!Array.isArray(readings)||readings.length<1||
    readings.length>16||!Number.isInteger(sweeps)||sweeps<1||sweeps>10)
    throw Error("Describe one fixed spectral collection and one to sixteen readings")
  const channels=collection==="complete"?["R","T","A"]:["R","T","A","U"]
  const ids=new Set(),knots=new Set(),groups=new Map()
  const forms=[target,...readings].map(({quantity,response,wing,...row},i)=>{
    if(![...channels,"missing"].includes(quantity)||response?.calibration!==undefined||
      Object.keys(row).some(k=>!i||!["id","value","abs_error"].includes(k)))
      throw Error("Specify a supported quantity with fixed calibrated response")
    if(i){
      const {id,value,abs_error:e}=row
      if(!label(id)||ids.has(id)||!Number.isFinite(value)||!Number.isFinite(e)||e<0)
        throw Error("Supply distinct readings with absolute error limits")
      ids.add(id)
    }
    if(wing!==undefined){
      if(!label(wing?.group)||!label(wing.source)||!Number.isFinite(wing.fraction)||
        wing.fraction<0||wing.fraction>1||
        Object.keys(wing).some(k=>!["source","group","fraction"].includes(k)))
        throw Error("Expected a sourced unknown spectral wing with known fractional power")
      if(groups.has(wing.group)&&groups.get(wing.group)!==wing.source)
        throw Error("Conflicting provenance for shared spectral wing")
      groups.set(wing.group,wing.source)
    }
    return {wing,form:profile(response,knots),selected:channels.map(c=>
      quantity==="missing"?c==="A"||c==="U":c===quantity)}
  })
  const axis=[...knots].sort((a,b)=>a-b)
  if((axis.length+groups.size)*forms.length**2*sweeps>50000)throw Error("Reduce profile complexity")
  // Each unknown probability distribution produces one normalized
  // channel vector shared by every occurrence. Add one constant cell
  // per independent group to the same support-function calculation.
  const wings=[...groups.keys()]
  const weights=forms.map(({form,wing})=>{
    const f=wing?.fraction??0
    const w=form.coefficients(axis).map(([a,b])=>[a*(1-f),b*(1-f)])
    for(const name of wings)w.push(wing?.group===name?[f,f]:[0,0])
    return w
  })
  for(const w of weights)if(!(Math.abs(w.reduce((s,[a,b])=>s+(a+b)/2,0)-1)<1e-10))
    throw Error("Unresolved profile normalization")
  // Search for exact linear response identities modulo the common
  // channel (the fractions sum to one). Use QR only to suggest weights.
  // Always validate the actual residual envelope on every segment.
  const vectors=forms.map(({selected},i)=>{
    const mean=selected.filter(Boolean).length/channels.length
    return selected.flatMap(active=>weights[i].flat().map(x=>(Number(active)-mean)*x))
  })
  const dot=(x,y)=>x.reduce((s,a,i)=>s+a*y[i],0)
  const basis=[],seed=readings.map(()=>0)
  for(let i=0;i<readings.length;i++){
    const v=vectors[i+1].slice(),c=seed.map((_,j)=>Number(i===j))
    for(let pass=0;pass<2;pass++)for(const [u,b] of basis){
      const p=dot(v,u)
      v.forEach((x,j)=>v[j]=x-p*u[j])
      c.forEach((x,j)=>c[j]=x-p*b[j])
    }
    const norm=Math.sqrt(dot(v,v))
    if(norm<1e-11)continue
    const q=v.map(x=>x/norm),b=c.map(x=>x/norm)
    basis.push([q,b])
    const coeff=dot(vectors[0],q)
    seed.forEach((x,j)=>seed[j]=x+coeff*b[j])
  }
  // A and uncollected power (or other unresolved channels) can be
  // indistinguishable to all readings. Try the whole class as well.
  const same=forms[0].selected.map((_,i)=>forms[0].selected.some((active,j)=>
    active&&forms.slice(1).every(r=>r.selected[i]===r.selected[j])))
  const mean=same.filter(Boolean).length/channels.length
  const group=same.flatMap(active=>weights[0].flat().map(x=>(Number(active)-mean)*x))
  const pooled=readings.map(()=>0)
  for(const [q,b] of basis){
    const scale=dot(group,q)
    pooled.forEach((x,j)=>pooled[j]=x+scale*b[j])
  }
  function certify(sign){
    function evaluate(v){
      const coeff=[sign,...v.map(x=>-x)]
      let total=0,scale=1
      readings.forEach(({value,abs_error:e},i)=>{
        total+=value*v[i]+e*Math.abs(v[i])
        scale+=Math.abs(v[i])*(1+Math.abs(value)+e)
      })
      for(let j=0;j<weights[0].length;j++){
        const lines=channels.map((_,i)=>{
          let a=0,b=0
          for(let m=0;m<forms.length;m++)if(forms[m].selected[i]){
            a+=coeff[m]*weights[m][j][0]
            b+=coeff[m]*weights[m][j][1]
          }
          return [a,b]
        })
        // Clip the interval where each affine channel dominates all
        // others. Count an exactly coincident line only once.
        for(let i=0;i<lines.length;i++){
          const [a,b]=lines[i]
          let lo=0,hi=1
          for(let m=0;m<lines.length;m++)if(i!==m){
            const x=a-lines[m][0],y=b-lines[m][1]
            if(x===0&&y===0){if(m<i)hi=0}
            else if(x<=0&&y<=0)hi=0
            else if(x<0)lo=Math.max(lo,x/(x-y))
            else if(y<0)hi=Math.min(hi,x/(x-y))
          }
          if(hi>lo)total+=(hi-lo)*(a+(b-a)*(lo+hi)/2)
        }
      }
      if(!Number.isFinite(total+scale))throw Error("Unresolved power certificate")
      return total+1e-10*scale
    }
    let c=readings.map(()=>0),value=evaluate(c)
    for(let pass=0;pass<sweeps;pass++){
      const previous=value
      // The common direction crosses flat coordinate faces, e.g. -A
      // with separate R and T observations.
      for(let i=-1;i<c.length;i++){
        const trial=x=>c.map((v,j)=>i===-1||i===j?v+x:v)
        let lo=-16,hi=16
        for(let k=0;k<66;k++){
          const a=(2*lo+hi)/3,b=(lo+2*hi)/3
          if(evaluate(trial(a))<evaluate(trial(b)))hi=b
          else lo=a
        }
        const next=trial((lo+hi)/2),cost=evaluate(next)
        if(cost<value){value=cost;c=next}
      }
      if(previous-value<1e-11)break
    }
    const candidates=[seed.map(x=>x*sign),pooled.map(x=>x*sign)]
    for(let i=0;i<c.length;i++){
      const v=vectors[i+1],norm=dot(v,v)
      if(norm>1e-20)candidates.push(c.map((_,j)=>j===i?sign*dot(vectors[0],v)/norm:0))
    }
    for(const v of candidates)if(v.every(x=>Math.abs(x)<1e5)){
      const cost=evaluate(v)
      if(cost<value){c=v;value=cost}
    }
    return {upper:value,coefficients:c}
  }
  const upper=certify(1),negative=certify(-1)
  const lo=Math.max(0,-negative.upper),hi=Math.min(1,upper.upper)
  return {source,channels,wings,ids:[...ids],quantity:target.quantity,upper,negative,
    status:hi<lo?"inconsistent":"outer_only",range:hi<lo?null:[lo,hi]}
}
