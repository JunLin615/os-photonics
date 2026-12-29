'use strict'
// Lossless single deposited layer between transparent half spaces.
// Unknowns are shared across all observations. Only fit rows prune boxes.
const check=(ok,msg)=>{if(!ok)throw new RangeError(msg)}
const named=s=>typeof s==='string'&&s.trim()
const positive=x=>Number.isFinite(x)&&x>0
const pair=x=>Array.isArray(x)&&x.length===2&&x.every(Number.isFinite)&&x[0]<=x[1]
const midpoint=([a,b])=>a+(b-a)/2
const parameters=['n','thickness_nm','witness_scale']

function sine2(a,b) {
  if(b-a>=Math.PI||b>1e7) return [0,1]
  const p=Math.sin(a)**2,q=Math.sin(b)**2
  const crosses=t=>Math.ceil(a/Math.PI-t-1e-12)<=Math.floor(b/Math.PI-t+1e-12)
  return [crosses(0)?0:Math.min(p,q),crosses(.5)?1:Math.max(p,q)]
}
// Bound the Airy mismatch by ratios of optical admittances. At fixed
// indices each ratio is monotone in transverse wavenumber magnitude.
function angular(spec,w,theta,p,quantity,minimum,axes,initial,approach){
  const {incident_n:n=1,substrate_n:m,witness}=spec
  const ai=axes.indexOf("angle_offset_deg"),wi=axes.indexOf("offset_nm")
  const q=(v,x)=>Math.sqrt((v-x)*(v+x))
  const y=(v,x)=>p==="s"?q(v,x):v*v/q(v,x)
  function transverse(box){
    const bi=axes.indexOf("backlash_deg")
    const gap=bi<0?[0,0]:box[bi]
    const [l,h]=box[ai].map((d,i)=>theta+d-approach*gap[approach===1?1-i:i]/2)
    check(l> -90&&h<90,"Calibrated angle outside range")
    const ends=[l,h].map(a=>n*Math.abs(Math.sin(a*Math.PI/180)))
    return [l<=0&&h>=0?0:Math.min(...ends),Math.max(...ends)]
  }
  const maxX=transverse(initial)[1]
  check([minimum,m,n].every(v=>q(v,maxX)>v*1e-5),"Require propagating calibrated range")
  const mismatch=([l,h])=>{
    const f=r=>(r-1)**2/(4*r)
    return [f(Math.max(l,Math.min(h,1))),Math.max(f(l),f(h))]
  }
  return box=>{
    const [[l,h],[d,e],scale]=box,[u,v]=witness?scale:[1,1]
    const [a,b]=wi<0?[0,0]:box[wi]
    check(w+a>0,"Nonpositive calibrated wavelength")
    const x=transverse(box)
    const f=sine2(2*Math.PI*q(l,x[1])*d*u/(w+b),2*Math.PI*q(h,x[0])*e*v/(w+a))
    function ratio(port){
      const candidates=[]
      for(const z of x){
        candidates.push(y(l,z)/y(port,z),y(h,z)/y(port,z))
        const peak=Math.SQRT2*z
        if(p==="p"&&l<peak&&peak<h)candidates.push(y(peak,z)/y(port,z))
      }
      return [Math.min(...candidates),Math.max(...candidates)]
    }
    const r=x.map(z=>y(n,z)/y(m,z)),A=mismatch([Math.min(...r),Math.max(...r)])
    const U=ratio(n),V=ratio(m),B=mismatch([U[0]*V[0],U[1]*V[1]])
    const t=(i,s)=>1/(1+A[i]*(1-s)+B[i]*s)
    const low=Math.min(...f.map(s=>t(1,s))),high=Math.max(...f.map(s=>t(0,s)))
    check(Number.isFinite(low+high),"Unresolved calibrated range")
    return quantity==="T"?[low,high]:[1-high,1-low]
  }
}
function sample(spec,{wavelength_nm:w,angle_deg:a,polarization:p,weight,approach},quantity,minimum,axes,initial) {
  check(positive(w)&&Number.isFinite(a)&&Math.abs(a)<90&&['p','s'].includes(p)&&positive(weight),
    'Invalid sample')
  const moving=axes.includes("backlash_deg")
  check(moving?approach===1||approach===-1:approach===undefined,"Require approach ±1 exactly when modeling backlash")
  if(axes.includes("angle_offset_deg"))return angular(spec,w,a,p,quantity,minimum,axes,initial,moving?approach:1)
  const {incident_n:n=1,substrate_n:m,witness}=spec
  const x=Math.abs(n*Math.sin(a*Math.PI/180))
  const q=v=>Math.sqrt((v-x)*(v+x))
  check(q(minimum)>minimum*1e-5&&q(m)>m*1e-5&&q(n)>n*1e-5,'Require propagating layers')
  const y=v=>p==='s'?q(v):v*v/q(v)
  const Y=y(n),S=y(m),A=(Y+S)**2,B=Y*S
  const g=v=>(v+B/v)**2
  const T=(v,f)=>4*B/(A*(1-f)+v*f)
  return box=>{
    const [[l,h],[d,e],scale,[a,b]=[0,0]]=box
    const [u,v]=witness?scale:[1,1]
    check(w+a>0,'Nonpositive calibrated wavelength')
    const [f0,f1]=sine2(2*Math.PI*q(l)*d*u/(w+b),2*Math.PI*q(h)*e*v/(w+a))
    // p admittance has a minimum at sqrt(2)*x. g has its own
    // stationary point at the geometric mean of the port admittances.
    const critical=Math.SQRT2*x
    const lo=p==='p'&&l<critical&&critical<h?y(critical):Math.min(y(l),y(h))
    const hi=Math.max(y(l),y(h)),peak=Math.max(g(lo),g(hi))
    const valley=g(Math.max(lo,Math.min(hi,Math.sqrt(B))))
    const low=Math.min(T(peak,f0),T(peak,f1)),high=Math.max(T(valley,f0),T(valley,f1))
    check(Number.isFinite(low+high),'Unresolved Airy range')
    return quantity==='T'?[low,high]:[1-high,1-low]
  }
}
module.exports=function feasible({source,specimens,observations,bounds,resolution,max_boxes=4096,plan}) {
  const axes=[...parameters,...['offset_nm','angle_offset_deg','backlash_deg'].filter(k=>bounds[k]!==undefined)]
  const record=v=>Object.fromEntries(axes.map((k,i)=>[k,v[i]]))
  const initial=axes.map(k=>bounds[k]),steps=axes.map(k=>resolution[k])
  check(named(source)&&initial.every((b,i)=>pair(b)&&(i>=3||b[0]>0))&&steps.every(positive)&&
    Number.isInteger(max_boxes)&&max_boxes>=1&&max_boxes<=32768,'Invalid search box or budget')
  if(axes.includes("backlash_deg"))check(axes.includes("angle_offset_deg")&&bounds.backlash_deg[0]>=0,
    "Backlash requires nonnegative full gap and specified zero bounds")
  const specs=new Map()
  for(const s of specimens) {
    check(named(s.id)&&named(s.source)&&!specs.has(s.id)&&positive(s.incident_n??1)&&
      positive(s.substrate_n)&&typeof s.witness==='boolean','Invalid specimen')
    specs.set(s.id,s)
  }
  const ids=new Set()
  let count=0
  const rows=observations.map(r=>{
    const {id,split,kind,source,instrument,specimen,quantity,samples,value,abs_error}=r
    check(named(id)&&!ids.has(id)&&named(source)&&named(instrument)&&specs.has(specimen)&&
      ['synthetic','measured'].includes(kind)&&['fit','holdout','probe'].includes(split)&&
      ['R','T'].includes(quantity)&&Array.isArray(samples)&&samples.length&&
      (split==='probe'||(Number.isFinite(value)&&Number.isFinite(abs_error)&&abs_error>=0)),
      'Invalid observation or missing provenance')
    ids.add(id)
    const evaluate=samples.map(s=>sample(specs.get(specimen),s,quantity,initial[0][0],axes,initial))
    const sum=samples.reduce((a,s)=>a+s.weight,0)
    check(positive(sum),'Invalid weights')
    count+=samples.length
    function range(box) {
      let lo=0,hi=0
      evaluate.forEach((fn,j)=>{
        const [a,b]=fn(box),w=samples[j].weight/sum
        lo+=w*a
        hi+=w*b
      })
      return [Math.max(0,lo-1e-10),Math.min(1,hi+1e-10)]
    }
    return {id,split,range,abs_error,min:value-abs_error,max:value+abs_error}
  })
  const fit=rows.filter(r=>r.split==='fit')
  check(fit.length&&count*max_boxes<=2e6,'Require fit data within search budget')
  const queue=[initial],kept=[]
  let rejected=0,inside=0,coarse=0
  for(let i=0;i<queue.length;i++) {
    const box=queue[i]
    let all=true,exclude=false
    for(const row of fit) {
      const [a,b]=row.range(box)
      if(a>row.max||b<row.min) { exclude=true; break }
      if(a<row.min||b>row.max) all=false
    }
    if(exclude) { rejected++; continue }
    const widths=box.map(([a,b],j)=>(b-a)/steps[j])
    const worst=Math.max(...widths),j=widths.indexOf(worst),mid=midpoint(box[j])
    if(worst>1&&queue.length+2<=max_boxes&&box[j][0]<mid&&mid<box[j][1]) {
      for(const span of [[box[j][0],mid],[mid,box[j][1]]]) {
        const next=box.slice()
        next[j]=span
        queue.push(next)
      }
      continue
    }
    if(all) inside++
    if(worst>1) coarse++
    kept.push({bounds:record(box),classification:all?'inside':'possible'})
  }
  // Only now access prediction ranges. Keep separated bands, since
  // a single convex hull can hide a rejected follow-up measurement.
  const predictions=rows.filter(r=>r.split!=='fit').map(row=>{
    const ranges=kept.map(k=>row.range(axes.map(a=>k.bounds[a]))).sort((a,b)=>a[0]-b[0])
    const bands=[]
    for(const [l,h] of ranges) {
      if(!bands.length||bands.at(-1)[1]<l) bands.push([l,h])
      else bands.at(-1)[1]=Math.max(h,bands.at(-1)[1])
    }
    return {id:row.id,split:row.split,bands,
      ...(row.split==='holdout'?{overlap:bands.some(([a,b])=>a<=row.max&&b>=row.min)}:{})}
  })
  const design=plan===undefined?{}:{design:require("./probechoice.cjs")(plan,
    kept.map(item=>({thickness_nm:item.bounds.thickness_nm,inside:item.classification==='inside',
      box:axes.map(k=>item.bounds[k])})),rows.filter(r=>r.split==='probe'))}
  return {...design,source,status:!kept.length?'excluded':coarse?'budget':inside?'covered':'possible',
    visited:queue.length,rejected,inside,coarse,boxes:kept,predictions}
}
