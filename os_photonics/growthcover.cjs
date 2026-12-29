"use strict"
const compile=require("./marginbound.cjs").compile
function check(ok,m){if(!ok)throw Error(m)}
const pair=x=>Array.isArray(x)&&x.length===2&&x.every(Number.isFinite)&&x[1]>=x[0]
const named=x=>typeof x==="string"&&x.trim()

// Independent thickness coordinates in growth order. At the end of
// stage j only the first j layers exist, with the newest on top.
module.exports=function growthcover({source,instrument,kind,layers,observations,
    witness,product,resolution_nm,max_boxes=4096,method='reflection',extinction,plan,gain_range}){
  const direct=method==='taylor'
  check(direct||method==='reflection','Unknown growth method')
  check(named(source)&&named(instrument)&&["synthetic","measured"].includes(kind)
    &&Array.isArray(layers)&&layers.length&&layers.every(l=>pair(l.range_nm)&&l.range_nm[0]>=0)
    &&Number.isFinite(resolution_nm)&&resolution_nm>0&&Number.isInteger(max_boxes)
    &&max_boxes>=1&&max_boxes<=32768&&Array.isArray(observations)&&observations.some(o=>o.split==="fit"),
    "Check metadata, growth ranges, fit and limits")
  check(observations.reduce((s,o)=>s+o.samples.length,0)*layers.length*max_boxes<=2e6,"Reduce search")
  // One unknown constant extinction coefficient, shared across observations.
  const variable=extinction!==undefined
  const k=variable?extinction.stage-1:-1
  const relative=variable&&extinction.mode==="scale"
  if(variable)check(direct&&Number.isInteger(k)&&k>=0&&k<layers.length
    &&(relative?Array.isArray(layers[k].n?.samples):
      (extinction.mode===undefined&&Number.isFinite(layers[k].n)&&layers[k].n>0))&&pair(extinction.range)
    &&extinction.range[0]>=0&&Number.isFinite(extinction.resolution)&&extinction.resolution>0,
    "Require Taylor, scalar n or scale mode with tabulated n,k, and nonnegative range")
  if(plan!==undefined)check(Number.isInteger(plan?.stage)&&plan.stage>=1&&plan.stage<=layers.length,
    "Specify growth stage for thickness discrimination")
  const calibrated=gain_range!==undefined
  if(calibrated)check(pair(gain_range)&&gain_range[0]>0&&observations.some(o=>o.split==="fit"&&o.apply_gain),
    "Specify a positive common gain and at least one affected fit")
  let effort=0,historyCost=0
  const ids=new Set()
  function prepare(o){
    const {id,stage:j,specimen,split,value,abs_error:e,samples,quantity}=o
    check(o.apply_gain===undefined||(calibrated&&typeof o.apply_gain==="boolean"),"Unknown gain")
    const base=specimen==="witness"?witness:specimen==="product"?product:null
    check(named(id)&&!ids.has(id)&&base&&["fit","holdout","probe"].includes(split)
      &&Number.isInteger(j)&&j>=1&&j<=layers.length&&(direct?["R","T","A","fringe"]:["R","T"]).includes(quantity)
      &&Array.isArray(samples)&&samples.length&&
      (split==="probe"||(Number.isFinite(value)&&Number.isFinite(e)&&e>=0)),
      "Check id, specimen, stage, uncertainty and quantity")
    const fringe=quantity==="fringe"
    check(fringe?o.reference_plane==="substrate"&&Number.isFinite(o.phase_rad)&&Math.abs(o.phase_rad)<=2*Math.PI:
      o.phase_rad===undefined&&o.reference_plane===undefined,"Require substrate fringe reference and phase within one turn")
    const motion=o.reference_motion
    if(motion!==undefined){
      check(fringe&&Array.isArray(motion?.history_s_nm)&&Object.keys(motion).every(key=>
        ["history_s_nm","source","clock","frame","window_s","interpolation","motion_bound","positive","gate"].includes(key)),
        "Use a synchronized piston history for the reference arm")
      historyCost+=samples.length*motion.history_s_nm.length
      check(historyCost<=2e6,"Reduce reference samples")
    }
    ids.add(id)
    const {incident_n=1,substrate_n,scale_range=[1,1],scale_parts=1}=base
    check(Number.isInteger(scale_parts)&&scale_parts>=1&&scale_parts<=64,"Require 1 to 64 scale parts")
    effort+=samples.length*j*scale_parts*max_boxes
    check(effort<=2e6,"Reduce scale partition or search")
    check(pair(scale_range)&&scale_range[0]>0&&Object.keys(base).every(k=>
      ["incident_n","substrate_n","scale_range","scale_parts"].includes(k)),"Require half spaces and positive scale")
    const stack={incident_n,substrate_n,layers:layers.slice(0,j).reverse().map(l=>({n:l.n,thickness_nm:0}))}
    const rays=samples.map(s=>{
      check(Number.isFinite(s.weight)&&s.weight>0&&Number.isFinite(s.angle_deg)&&s.angle_deg>=0
        &&s.angle_deg<90&&Number.isFinite(s.wavelength_nm)&&s.wavelength_nm>0
        &&["s","p"].includes(s.polarization)&&s.coherence===undefined,"Invalid ray")
      if(!direct)return compile(stack,s)
      let phasor
      if(fringe){
        const exposure=motion===undefined?{status:"integrated",coherence:[1,0]}:
          require("./piston.cjs")({...motion,wavelength_nm:s.wavelength_nm,theta_rad:0,rate_e_s:1})
        if(exposure.status==="unresolved")throw Error("Unresolved reference motion: "+exposure.reason)
        const [x,y]=(exposure.nominal??exposure).coherence
        const c=Math.cos(o.phase_rad),d=Math.sin(o.phase_rad)
        phasor={mean:[x*c-y*d,x*d+y*c],error:exposure.coherence_radius??0}
      }
      const at=require("./materials.cjs").indexAt
      const media=[incident_n,...stack.layers.map(l=>l.n),substrate_n].map(m=>at(m,s.wavelength_nm))
      return (center,radius,kRange,scale)=>{
        const active=variable&&k<j
        const m=media.slice()
        let loss
        if(active){
          const [a,b]=kRange
          const [n,nominal]=media[j-k],factor=relative?nominal:1
          loss={index:j-k,radius:factor*((b-a)/2)}
          m[j-k]=[n,factor*(a+(b-a)/2)]
        }
        return require("./taylordisk.cjs")(m,center,s.angle_deg,
          s.polarization,scale,[],quantity,undefined,undefined,[],radius,loss,phasor)(s.wavelength_nm,s.wavelength_nm)
      }
    })
    const total=samples.reduce((a,b)=>a+b.weight,0)
    check(Number.isFinite(total),"Weight overflow")
    function range(box){
      if(scale_parts===1)return part(box,scale_range)
      const [a,b]=scale_range
      let low=1,high=0,left=a
      for(let i=1;i<=scale_parts;i++){
        const right=i===scale_parts?b:a+(b-a)*(i/scale_parts)
        const [l,h]=part(box,[left,right])
        low=Math.min(low,l)
        high=Math.max(high,h)
        left=right
      }
      return [low,high]
    }
    function part(box,scale){
      if(direct){
        const span=box.slice(0,j).reverse()
        const center=span.map(([l,h])=>l+(h-l)/2),radius=span.map(([l,h])=>(h-l)/2)
        const keys=["center","slope","drift","angular","radius"]
        const terms=keys.map(()=>0)
        rays.forEach((run,i)=>{
          const result=run(center,radius,box[layers.length],scale)
          keys.forEach((key,k)=>{terms[k]+=samples[i].weight/total*result[key]})
        })
        const error=terms.slice(1).reduce((s,v)=>s+Math.abs(v),1e-12)
        return [Math.max(0,terms[0]-error),Math.min(1,terms[0]+error)]
      }
      const b=[[1,1],...box.slice(0,j).reverse().map(([l,h])=>[l*scale[0],h*scale[1]])]
      let lo=0,hi=0
      rays.forEach((run,i)=>{
        const [a,c]=run(b),w=samples[i].weight/total
        lo+=a*w;hi+=c*w
      })
      check(lo<=hi&&Number.isFinite(hi),"Unresolved interval")
      return quantity==="R"?[lo,hi]:[1-hi,1-lo]
    }
    return {id,split,range,apply:o.apply_gain,abs_error:e,accept:split==="probe"?null:[value-e,value+e]}
  }
  const rows=observations.map(prepare),fit=rows.filter(o=>o.split==="fit")
  const queue=[layers.map(l=>l.range_nm)],boxes=[]
  if(variable)queue[0].push(extinction.range)
  let visited=0,budget=false
  for(let i=0;i<queue.length;i++){
    const box=queue[i]
    visited++
    let inside=true,reject=false
    let [low,high]=gain_range??[1,1]
    for(const o of fit){
      const [a,b]=o.range(box),[u,v]=o.accept
      if(o.apply){
        if(b*high<u||a*low>v){reject=true;break}
        if(b>0)low=Math.max(low,u/b-1e-12)
        if(a>0)high=Math.min(high,v/a+1e-12)
        if(high<low){reject=true;break}
        if(a*gain_range[0]<u||b*gain_range[1]>v)inside=false
        continue
      }
      if(b<u||a>v){reject=true;break}
      if(a<u||b>v)inside=false
    }
    if(reject)continue
    const widths=box.map(([a,b],i)=>(b-a)/(i===layers.length?extinction.resolution:resolution_nm))
    const j=widths.indexOf(Math.max(...widths))
    if(!inside&&widths[j]>1){
      const [a,b]=box[j],m=a+(b-a)/2
      if(queue.length+2<=max_boxes&&m>a&&m<b){
        for(const sub of [[a,m],[m,b]])queue.push(box.map((x,k)=>k===j?sub:x))
        continue
      }
      budget=true
    }
    boxes.push({...(calibrated?{gain_range:[low,high]}:{}),range_nm:box.slice(0,layers.length),inside,...(variable?{[relative?"k_scale_range":"k_range"]:box.at(-1)}:{})})
  }
  if(!boxes.length)return {method,status:"excluded",visited,boxes}
  function read(o,b){
    const [l,h]=o.range(variable?[...b.range_nm,b.k_range??b.k_scale_range]:b.range_nm)
    return o.apply?[l*b.gain_range[0],h*b.gain_range[1]]:[l,h]
  }
  const predictions=rows.filter(o=>o.split!=="fit").map(o=>{
    let lo=Infinity,hi=0,overlap=false
    for(const b of boxes){
      const [l,h]=read(o,b)
      lo=Math.min(lo,l);hi=Math.max(hi,h)
      if(o.accept&&l<=o.accept[1]&&h>=o.accept[0])overlap=true
    }
    return {id:o.id,range:[lo,hi],...(o.accept?{excluded:!overlap}:{})}
  })
  const design=plan===undefined?{}:{design:require("./probechoice.cjs")(plan,
    boxes.map(b=>({thickness_nm:b.range_nm[plan.stage-1],inside:b.inside,
      box:b})),rows.filter(o=>o.split==="probe").map(o=>({...o,range:b=>read(o,b)})))}
  return {method,...design,status:budget?"budget":boxes.some(b=>b.inside)?"covered":"possible",visited,boxes,predictions}
}
