'use strict'
const {compile}=require('./marginbound.cjs')
function check(ok,msg) {
  if(!ok) throw new RangeError(msg)
}
const axis=v=>Array.isArray(v)&&v.length===2&&v.every(Number.isFinite)&&v[0]<v[1]&&
  Number.isFinite(v[1]-v[0])

// Uniform illumination. A site's statistical weight conveys no spatial extent.
module.exports=function footprint(input,layers,rows,totalWeight,sites,atol) {
  const {source,x_mm:x,y_mm:y,shape,slope_nm_per_mm:L,error_nm:e}=input.footprint??{}
  check(typeof source==='string'&&source.trim()&&axis(x)&&axis(y)&&Array.isArray(shape)&&
    shape.length===2&&shape.every(n=>Number.isInteger(n)&&n>0)&&
    [L,e].every(a=>Array.isArray(a)&&a.length===layers.length&&
      a.every(v=>Number.isFinite(v)&&v>=0)), 'Invalid footprint, source or layer bounds')
  const [nx,ny]=shape, count=nx*ny
  check((sites.length**2+count*(sites.length+rows.length))*layers.length<=1e6,
    'Reduce footprint budget')
  // Pairwise cone compatibility permits a simultaneous extension of all site intervals.
  sites.forEach((s,i)=>{
    for(let j=0;j<i;j++) {
      const t=sites[j],r=Math.hypot(s.x_mm-t.x_mm,s.y_mm-t.y_mm)
      layers.forEach((_,k)=>check(Math.abs(s.thickness_nm[k]-t.thickness_nm[k])<=
        2*e[k]+L[k]*r,'Conflicting footprint thickness constraints'))
    }
  })
  const {method='reflection',layer_span:span}=input.footprint
  check(['taylor','reflection'].includes(method),'Unknown footprint method')
  if(span!==undefined) check(method==='taylor'&&Array.isArray(span)&&span.length===2&&
    span.every(Number.isInteger)&&span[0]>=0&&span[0]<span[1]&&span[1]<=layers.length,
    'Invalid half-open layer span')
  const direct=method==='taylor'?require('./batchloss.cjs')(input,rows,totalWeight,span):null
  const models=direct?[]:rows.map(row=>({bound:compile(input,row),weight:row.weight/totalWeight}))
  const forbidden=input.allowed_materials&&layers.some(l=>!input.allowed_materials.includes(l.material_id))
  const step=(a,n)=>Array.from({length:n+1},(_,i)=>i===n?a[1]:a[0]+(a[1]-a[0])*(i/n))
  const X=step(x,nx),Y=step(y,ny)
  const beam=input.footprint.gaussian===undefined?null:require('./batchbeam.cjs')(input.footprint,X,Y)
  const spec=input.footprint.ray_beams
  let profiles=null
  if(spec!==undefined){
    check(!beam&&spec&&typeof spec.source==='string'&&spec.source.trim()&&
      Number.isFinite(spec.power_W)&&spec.power_W>0&&Array.isArray(spec.profiles)&&
      spec.profiles.length===rows.length&&rows.length<=64,'One profile per optical sample required')
    profiles=spec.profiles.map((g,k)=>{
      const row=rows[k]
      check(g&&g.power_W===undefined&&g.diagonal===undefined&&g.influence===undefined&&
        g.wavelength_nm===row.wavelength_nm&&g.angle_deg===row.angle_deg&&
        g.polarization===row.polarization,'Check profile order, conditions and total power')
      const gaussian={...g,power_W:spec.power_W*(row.weight/totalWeight)}
      const accumulator=require('./batchbeam.cjs')({...input.footprint,gaussian},X,Y)
      const evaluate=direct?require('./batchloss.cjs')(input,[row],row.weight,span):null
      return {row,accumulator,evaluate}
    })
  }
  const joint=input.footprint.spot_marginals
  let channels,key
  if(joint!==undefined){
    const names={R:'reflected_W',T:'transmitted_W',A:'absorbed_W',selected_A:'selected_absorbed_W'}
    check(!beam&&!profiles&&joint&&Object.hasOwn(names,joint.quantity)&&
      (joint.quantity!=='selected_A'||span)&&Number.isFinite(joint.power_W)&&joint.power_W>0&&
      Array.isArray(joint.spots)&&joint.spots.length&&joint.spots.length+rows.length<=64&&
      joint.spots.length*rows.length*count<=200000&&joint.monitor===undefined,
      'Supply bounded spot marginals and a supported quantity')
    key=names[joint.quantity]
    channels=joint.spots.map(g=>{
      check(g&&Number.isFinite(g.weight)&&g.weight>0&&Object.keys(g).every(k=>
        ['weight','center_x_mm','center_y_mm','radius_mm'].includes(k)),
        'Expected weighted Gaussian templates independent of optical samples')
      return rows.map(()=>require('./batchbeam.cjs')({...input.footprint,gaussian:{...g,power_W:1}},X,Y))
    })
    profiles=rows.map((row,k)=>({
      evaluate:direct?require('./batchloss.cjs')(input,[row],row.weight,span):null,
      accumulator:{add(...args){for(const spot of channels)spot[k].add(...args)}}
    }))
  }
  let pass=0,fail=0
  const mean={R:[0,0],T:[0,0],A:[0,0]}
  if(span) mean.selected_A=[0,0]
  for(let i=0;i<nx;i++) for(let j=0;j<ny;j++) {
    check(X[i+1]>X[i]&&Y[j+1]>Y[j],'Unresolved footprint grid')
    let inside=!forbidden, outside=!!forbidden
    function assess(lo,hi,[a,b],pad=0) {
      if(lo<a-pad||hi>b+pad) inside=false
      if(hi<a-pad||lo>b+pad) outside=true
    }
    const distances=sites.map(s=>Math.hypot(
      Math.max(Math.abs(X[i]-s.x_mm),Math.abs(X[i+1]-s.x_mm)),
      Math.max(Math.abs(Y[j]-s.y_mm),Math.abs(Y[j+1]-s.y_mm))))
    const boxes=layers.map((layer,k)=>{
      let lo=0,hi=Infinity
      sites.forEach((s,m)=>{
        const radius=e[k]+L[k]*distances[m]
        lo=Math.max(lo,s.thickness_nm[k]-radius)
        hi=Math.min(hi,s.thickness_nm[k]+radius)
      })
      check(lo<=hi&&Number.isFinite(hi),'Unresolved thickness interval')
      if(layer.bounds_nm) assess(lo,hi,layer.bounds_nm)
      return [lo,hi]
    })
    const offsets=direct?null:boxes.map((box,k)=>box.map(v=>v-layers[k].thickness_nm))
    let a=0,b=0
    for(const {bound,weight} of models) {
      const [l,h]=bound([[1,1],...offsets])
      a+=l*weight
      b+=h*weight
    }
    check(Number.isFinite(a+b)&&a<=b,'Unresolved optical interval')
    const power=direct?direct(boxes):{R:[a,b],T:[1-b,1-a],A:[0,0]}
    for(const [key,limit] of Object.entries(input.limits??{})) assess(...power[key],limit,atol)
    if(beam) beam.add(i,j,power,inside,outside)
    if(profiles)profiles.forEach(({accumulator,evaluate},k)=>{
      let local
      if(evaluate)local=evaluate(boxes)
      else{
        const [l,h]=models[k].bound([[1,1],...offsets])
        local={R:[l,h],T:[1-h,1-l],A:[0,0]}
      }
      accumulator.add(i,j,local,inside,outside)
    })
    if(inside) pass++
    if(outside) fail++
    for(const [key,[l,h]] of Object.entries(power)) {
      check(l<=h&&Number.isFinite(l+h),'Inconsistent footprint bounds')
      mean[key][0]+=l/count
      mean[key][1]+=h/count
    }
  }
  let ray_beams
  if(profiles&&!channels){
    const samples=profiles.map(({row,accumulator})=>{
      const {on_passing_area_W,...values}=accumulator.result()
      return {...row,...values}
    })
    ray_beams={source:spec.source,power_W:spec.power_W,samples}
    for(const key of ['intercepted_W','outside_W','reflected_W','transmitted_W','absorbed_W',
                      ...(span?['selected_absorbed_W']:[])])
      ray_beams[key]=[0,1].map(i=>samples.reduce((s,r)=>s+r[key][i],0))
  }
  const coupling=channels?require('./batchcoupling.cjs')(joint,rows,totalWeight,
    channels.map(row=>row.map(m=>m.result()[key]))):undefined
  return {source,shape,...(coupling?{coupling}:{}),...(ray_beams?{ray_beams}:{}),...(beam?{gaussian:beam.result()}:{}),method,mean,
    pass_fraction:[pass/count,(count-fail)/count],unresolved_fraction:(count-pass-fail)/count}
}
