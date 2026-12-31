'use strict'
const {compile}=require('./marginbound.cjs')
const check=(ok,message)=>{if(!ok)throw new RangeError(message)}
const named=x=>typeof x==='string'&&x.trim()
const pair=x=>Array.isArray(x)&&x.length===2&&x.every(Number.isFinite)&&x[0]<=x[1]
const overlap=([a,b],[l,h])=>a<=h&&b>=l
const inside=([a,b],[l,h])=>a>=l&&b<=h
const mid=([a,b])=>a+(b-a)/2

// Every retained box may contribute a pass, a fail, or both. A box with
// uncertain grade has a self-pair which no probe can separate at this resolution.
function plan(boxes,probes) {
  if(!boxes.length||!probes.length)return null
  if(boxes.length**2*probes.length>4e6)return {status:'over_budget'}
  const size=1<<probes.length,counts=Array(size).fill(0)
  for(const a of boxes)if(a.grade!=='fail')for(const b of boxes)if(b.grade!=='pass'){
    let mask=0
    probes.forEach(({index,e},i)=>{
      const x=a.ranges[index],y=b.ranges[index]
      if(x[0]-y[1]>2*e+1e-12||y[0]-x[1]>2*e+1e-12)mask|=1<<i
    })
    counts[mask]++
  }
  // Subset sums count pairs with no separating option in the selected mask.
  for(let bit=1;bit<size;bit*=2)for(let m=0;m<size;m++)if(m&bit)counts[m]+=counts[m^bit]
  let best
  for(let m=0;m<size;m++){
    const remaining=counts[size-1-m],selected=probes.filter((_,i)=>m&(1<<i))
    const cost=selected.reduce((s,p)=>s+p.cost,0)
    if(!best||remaining<best.remaining||(remaining===best.remaining&&cost<best.cost))
      best={remaining,cost,selected:selected.map(p=>p.id)}
  }
  return {...best,pairs:counts[size-1],status:best.remaining?'partial':counts[size-1]?'separated':'decided'}
}

module.exports=function processcover({source,kind,stacks,rows,min_pass,scale_range=[1,1],
                                        layer_radius_nm,resolution_nm,max_boxes=1023,instruments=[],error_axes=[]}){
  check(named(source)&&['synthetic','measured'].includes(kind)&&Array.isArray(stacks)&&stacks.length&&
    Array.isArray(rows)&&rows.length&&pair(scale_range)&&scale_range[0]>0&&
    Number.isFinite(resolution_nm)&&resolution_nm>0&&Number.isInteger(max_boxes)&&max_boxes>0&&
    max_boxes<=16383&&Array.isArray(layer_radius_nm)&&layer_radius_nm.length<=1024&&layer_radius_nm.every(x=>Number.isFinite(x)&&x>=0),
    'Check provenance and process bounds')
  const devices=new Map(),units=new Map()
  check(Array.isArray(error_axes)&&error_axes.length<=128,'Check error axes')
  const coordinates=new Map(),used=new Set()
  error_axes.forEach(({id,source,resolution},i)=>{
    check(named(id)&&named(source)&&!coordinates.has(id)&&Number.isFinite(resolution)&&
      resolution>0&&resolution<=2,'Supply unique error axis, source and resolution in (0,2]')
    coordinates.set(id,1+layer_radius_nm.length+i)
  })
  function coordinate(id){
    check(coordinates.has(id),'Unknown error axis')
    used.add(id)
    return coordinates.get(id)
  }
  const independent=[]
  let longest=0
  for(const {id,stack,axes,unit,index_errors,substrate_error,layer_errors_nm,method='reflection'} of stacks){
    check(['reflection','taylor'].includes(method),'Use reflection or taylor')
    if(method==='taylor'&&stack.substrate_thickness_nm===undefined)
      check(['back_layers','exit_n','coherence','alpha_power_m_inv'].every(k=>stack[k]===undefined),
        'Rear data require substrate_thickness_nm')
    const layers=stack.layers.concat(stack.back_layers??[])
    check(named(id)&&!devices.has(id)&&layers.length&&Array.isArray(axes)&&axes.length===layers.length,
      'Name each stack and map every layer to a process axis or null')
    if(unit!==undefined){
      check(named(unit),'Name the product unit')
      if(!units.has(unit))units.set(unit,[])
    }
    const start=1+layer_radius_nm.length+error_axes.length+independent.length
    if(layer_errors_nm!==undefined){
      check(Array.isArray(layer_errors_nm)&&layer_errors_nm.length===layers.length&&
        layer_errors_nm.every(pair)&&independent.length+layers.length<=1024,
        'Give one independent thickness interval per coating layer (1024 total)')
      independent.push(...layer_errors_nm)
    }
    layers.forEach(({thickness_nm:d,bounds_nm:b},i)=>{
      const k=axes[i]
      check(k===null||(Number.isInteger(k)&&k>=0&&k<layer_radius_nm.length),'Unknown thickness axis')
      const r=k===null?0:layer_radius_nm[k]
      const [u,v]=layer_errors_nm?.[i]??[0,0]
      check(Number.isFinite(d)&&d>=0&&pair(b)&&b[0]>=0&&
        inside([d*scale_range[0]-r+u,d*scale_range[1]+r+v],b),
        'Entire thickness range must meet manufacturing limits')
      longest=Math.max(longest,d)
    })
    let errors
    if(index_errors!==undefined){
      check(Array.isArray(index_errors)&&index_errors.length===axes.length,
        'Map each layer to an index error or null')
      errors=index_errors.map(e=>{
        if(e===null)return null
        const {delta_n=0,delta_k=0}=e
        check((e.delta_n!==undefined||e.delta_k!==undefined)&&Number.isFinite(delta_n)&&
          Number.isFinite(delta_k)&&(method==='taylor'||delta_k===0),
          'Supply signed index shifts, with Taylor for extinction')
        return {coordinate:coordinate(e.axis),delta_n,delta_k}
      })
    }
    let gap
    if(substrate_error!==undefined){
      const d=stack.substrate_thickness_nm,delta=substrate_error?.delta_nm
      check(method==='taylor'&&Number.isFinite(d)&&Number.isFinite(delta)&&
        d>Math.abs(delta)&&Number.isFinite(d+Math.abs(delta)),
        'Supply signed substrate shift on a positive finite Taylor plate')
      gap={coordinate:coordinate(substrate_error.axis),delta}
    }
    function offsets(box){
      return axes.map((k,i)=>{
        const shared=k===null?[0,0]:box[k+1]
        return layer_errors_nm?shared.map((x,j)=>x+box[start+i][j]):shared
      })
    }
    devices.set(id,{stack,axes,unit,method,errors,layers,gap,offsets})
  }
  check(Number.isInteger(min_pass)&&min_pass>0&&min_pass<=units.size,'Check required lot count')
  const ids=new Set(),probes=[],fit=[],verify=[],held=[]
  const meters=require('./process_meter.cjs')(instruments,rows,max_boxes)
  const calibrated=instruments.length>0
  const hasVerify=rows.some(r=>r.role==='verify')
  let work=0
  const evaluate=rows.map(({id,device,quantity,samples,role,value,abs_error:e,cost,limits,layer_span:span},index)=>{
    check(named(id)&&!ids.has(id)&&devices.has(device)&&
      Array.isArray(samples)&&samples.length,'Check row id, device, quantity and samples')
    ids.add(id)
    const {stack,axes,unit,method,errors,layers,gap,offsets}=devices.get(device)
    const loss=method==='taylor'
    const enclose=stack.substrate_thickness_nm===undefined?
      require('./batchloss.cjs'):require('./process_plate.cjs')
    const quantities=loss?['R','T','A','selected_A']:['R','T']
    if(loss&&stack.substrate_thickness_nm!==undefined)quantities.push('substrate_A')
    check(quantities.includes(quantity),'Unsupported power quantity')
    check(quantity==='selected_A'?pair(span)&&span.every(Number.isInteger)&&span[0]>=0&&
      span[0]<span[1]&&span[1]<=axes.length:span===undefined,'Give a half-open layer_span for selected_A only')
    if(role==='target'){
      check(unit!==undefined&&pair(limits)&&inside(limits,[0,1]),'Give product power limits')
      units.get(unit).push({index,limits})
    }else if(rows[index].instrument!==undefined){
      if(role==='holdout')held.push(meters.observations.find(r=>r.index===index))
    }else{
      check(Number.isFinite(e)&&e>=0,'Supply absolute power error')
      if(role==='probe'){
        check(Number.isSafeInteger(cost)&&cost>0&&cost<=1e12,'Use positive integer probe costs')
        probes.push({index,id,e,cost})
      }else{
        check(['fit','verify','holdout'].includes(role)&&Number.isFinite(value),'Check observation')
        const group=role==='fit'?fit:role==='verify'?verify:held
        group.push({index,id,limits:[value-e,value+e]})
      }
    }
    work+=samples.length*(1+axes.length)*max_boxes
    check(work<=2e6,'Reduce sample count or box budget')
    const total=samples.reduce((s,r)=>s+r.weight,0)
    check(Number.isFinite(total)&&total>0,'Check weight sum')
    const response=rows[index].response_axis
    const channel=response===undefined?null:coordinate(response)
    const mode=rows[index].response_mode??'normalized',absolute=mode==='absolute'
    check((absolute||mode==='normalized')&&(role!=='target'||(!absolute&&channel===null)),
      'Response requires a measurement row and normalized or absolute mode')
    const rays=samples.map(r=>{
      if(r.waist_nm!==undefined)check(loss&&stack.substrate_thickness_nm!==undefined&&
        Number.isFinite(r.waist_nm)&&r.waist_nm>0,'Specify positive Gaussian radius on a Taylor plate')
      if(r.slit_nm!==undefined)check(r.waist_nm!==undefined&&['R','T'].includes(quantity)&&
        pair(r.slit_nm)&&r.slit_nm[0]<r.slit_nm[1],'Specify an increasing slit for Gaussian R or T only')
      if(r.coherence_error===undefined)return r
      const e=r.coherence_error
      check(loss&&stack.substrate_thickness_nm!==undefined&&Number.isFinite(e?.delta),
        'Supply a finite coherence shift on a Taylor plate')
      return {...r,coherence_error:{coordinate:coordinate(e.axis),delta:e.delta}}
    })
    const terms=rays.map(r=>{
      check(Number.isFinite(r.weight)&&r.weight>0&&['s','p'].includes(r.polarization)&&
        Number.isFinite(r.wavelength_nm)&&r.wavelength_nm>0&&Number.isFinite(r.angle_deg)&&
        Math.abs(r.angle_deg)<90&&(r.coherence===undefined||stack.substrate_thickness_nm!==undefined),
        'Check ray data')
      const slope=r.relative_response
      check(channel===null?slope===undefined:Number.isFinite(slope)&&Math.abs(slope)<1,
        'Provide relative_response in (-1,1) with response_axis only')
      const efficiency=r.efficiency
      check(absolute?Number.isFinite(efficiency)&&efficiency>=0&&efficiency*(1+Math.abs(slope??0))<=1:
        efficiency===undefined,'Supply passive efficiency for absolute response only')
      const range=loss?(absolute||channel!==null?
        enclose(stack,[r],r.weight,span,errors,gap):null):errors?
        require('./process_index.cjs')(stack,r,errors,axes):compile(stack,r)
      return {weight:r.weight/total,slope:slope??0,efficiency:efficiency??1,range}
    })
    const joint=loss&&!absolute&&channel===null?
      enclose(stack,rays,total,span,errors,gap):null
    return box=>{
      const deltas=offsets(box)
      const thickness=loss?layers.map(({thickness_nm:d},i)=>box[0].map((f,j)=>
        d*f+deltas[i][j])):null
      if(joint){
        const range=joint(thickness,box)[quantity]
        check(pair(range),'Unresolved Taylor range')
        return range
      }
      const local=errors?box:[box[0],...deltas]
      const values=terms.map(t=>{
        if(loss){
          const range=t.range(thickness,box)[quantity]
          check(pair(range),'Unresolved Taylor range')
          return range
        }
        const [l,h]=t.range(local,deltas)
        return quantity==='R'?[l,h]:[1-h,1-l]
      })
      // With fixed optical bounds the normalized endpoints are linear
      // fractional. Absolute detected fractions are affine instead.
      let lo=1,hi=0
      for(const z of channel===null?[0]:box[channel]){
        let a=0,b=0,sum=0
        terms.forEach(({weight,slope,efficiency},i)=>{
          const u=weight*efficiency*(1+z*slope)
          a+=u*values[i][0]
          b+=u*values[i][1]
          sum+=u
        })
        const norm=absolute||channel===null?1:sum
        lo=Math.min(lo,a/norm)
        hi=Math.max(hi,b/norm)
      }
      check(Number.isFinite(lo+hi)&&lo<=hi,'Invalid optical range')
      return [Math.max(0,lo-1e-12),Math.min(1,hi+1e-12)]
    }
  })
  check([...units.values()].every(v=>v.length)&&probes.length<=12,'Need targets per unit and at most 12 probes')
  const size=[longest,...layer_radius_nm.map(()=>1)]
  const queue=[[scale_range,...layer_radius_nm.map(v=>[-v,v])]],boxes=[]
  check(used.size===coordinates.size,'Unused error axis')
  for(const axis of error_axes){
    queue[0].push([-1,1])
    size.push(resolution_nm/axis.resolution)
  }
  queue[0].push(...independent)
  size.push(...independent.map(()=>1))
  let visited=0,budget=false
  while(visited<queue.length){
    const box=queue[visited++],ranges=evaluate.map(f=>f(box))
    const possible=({index,limits})=>overlap(ranges[index],limits)
    const certain=({index,limits})=>inside(ranges[index],limits)
    if(!fit.every(possible))continue
    const calibration=meters.evaluate(ranges,false)
    if(!calibration)continue
    const widths=box.map(([a,b],i)=>(b-a)*size[i])
    const k=widths.indexOf(Math.max(...widths)),[l,h]=box[k],m=mid(box[k])
    if(widths[k]>resolution_nm){
      if(queue.length+2<=max_boxes&&l<m&&m<h){
        for(const span of [[l,m],[m,h]]){
          const next=box.slice()
          next[k]=span
          queue.push(next)
        }
        continue
      }
      budget=true
    }
    let low=0,high=0
    for(const targets of units.values()){
      if(targets.every(certain))low++
      if(targets.every(possible))high++
    }
    const grade=low>=min_pass?'pass':high<min_pass?'fail':'unresolved'
    const joint=hasVerify?meters.evaluate(ranges,true):calibration
    const fullyInside=fit.every(certain)&&calibration.every(c=>c.witness)
    const verification=!verify.every(possible)||!joint?'excluded':
      verify.every(certain)&&joint.every(c=>c.witness)?'inside':'possible'
    boxes.push({box,ranges,grade,pass_count:[low,high],inside:fullyInside,verification,
      ...(calibrated?{calibration,...(hasVerify?{joint_calibration:joint}:{})}:{})})
  }
  function summary(active,condition){
    const count=active.filter(v=>v.inside&&(!condition||v.verification==='inside')).length
    const status=!active.length?'excluded':count?'feasible':'possible'
    const low=Math.min(...active.map(v=>v.pass_count[0])),high=Math.max(...active.map(v=>v.pass_count[1]))
    const decision=!count?'unresolved':low>=min_pass?'pass':high<min_pass?'fail':'unresolved'
    const holdouts=held.map(row=>({id:row.id,overlap:active.some(v=>row.instrument===undefined?
      overlap(v.ranges[row.index],row.limits):meters.overlaps(v.ranges,condition,row))}))
    return {status,decision,inside:count,retained:active.length,pass_count:active.length?[low,high]:null,
      holdouts,plan:plan(active,probes)}
  }
  return {source,kind,visited,budget,row_ids:[...ids],...(error_axes.length?{error_axes}:{}),boxes,initial:summary(boxes,false),
    ...(hasVerify?{conditioned:summary(boxes.filter(v=>v.verification!=='excluded'),true)}:{})}
}
