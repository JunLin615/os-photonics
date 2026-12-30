'use strict'
const predict=require('./calibrate.cjs').weightedPower
const check=(v,msg)=>{if(!v)throw Error(msg)}

// For each ending tick j minimize the preceding cost over j-hi..j-lo.
// Each feasible index enters and leaves the ordered queue at most once.
function step(cost,lo,hi) {
  const queue=[],value=[],prev=[]
  let head=0
  for(let j=0;j<cost.length;j++) {
    while(head<queue.length&&queue[head]<j-hi)head++
    const k=j-lo
    if(k>=0&&Number.isFinite(cost[k])) {
      while(head<queue.length&&cost[queue.at(-1)]>cost[k])queue.pop()
      queue.push(k)
    }
    value.push(head<queue.length?cost[queue[head]]:Infinity)
    prev.push(head<queue.length?queue[head]:-1)
  }
  return {value,prev}
}
function bands(ticks,h) {
  const result=[]
  for(const i of ticks) {
    if(!result.length||result.at(-1)[1]+1!==i)result.push([i,i])
    else result.at(-1)[1]=i
  }
  return result.map(pair=>pair.map(i=>i*h))
}

// Integrate the piecewise-linear response table over a shutter interval.
// Constant growth in the frame makes thickness an affine clock.
function exposure(values) {
  const area=[0]
  for(let j=1;j<values.length;j++)area.push(area[j-1]+(values[j-1]+values[j])/2)
  function value(x) {
    const i=Math.floor(x)
    return x===i?values[i]:values[i]+(x-i)*(values[i+1]-values[i])
  }
  return (x,y)=>{
    const i=Math.ceil(x),j=Math.floor(y)
    if(i>j||x===y)return (value(x)+value(y))/2
    const a=(i-x)*(value(x)+values[i])/2
    const b=(y-j)*(value(y)+values[j])/2
    return (a+b+(area[j]-area[i]))/(y-x)
  }
}

// Unlike a snapshot, a finite exposure can distinguish predecessors
// of the same tick. The backward pass transposes the very same edges.
function edges(cost,row,reverse=false) {
  const value=cost.map(()=>Infinity),prev=cost.map(()=>-1)
  for(let j=row.lo;j<cost.length;j++) {
    for(let i=Math.max(0,j-row.hi);i<=(row.first?0:j-row.lo);i++) {
      const from=reverse?j:i,to=reverse?i:j
      if(!Number.isFinite(cost[from]))continue
      const v=cost[from]+row.score(i,j)
      check(Number.isFinite(v),"Unresolved exposure residual")
      if(v<value[to]){value[to]=v;prev[to]=from}
    }
  }
  return {value,prev}
}

// For each crossed tick choose a duration in [h/vmax,h/vmin].
// Extreme time-averages allocate spare seconds to the lowest/highest
// tick-mean powers. Every intermediate power uses a convex combination.
function dwell(values,i,j,dt,h,rate,target) {
  const n=j-i
  check(n>0,"Bounded growth needs at least one crossed tick")
  const mean=Array.from({length:n},(_,k)=>(values[i+k]+values[i+k+1])/2)
  const order=mean.map((_,k)=>k).sort((a,b)=>mean[a]-mean[b])
  const low=h/rate[1],high=h/rate[0]
  function extreme(indices) {
    const durations=mean.map(()=>low)
    let spare=dt-low*n
    for(const k of indices){
      const extra=Math.max(0,Math.min(high-low,spare))
      durations[k]+=extra
      spare-=extra
    }
    check(Math.abs(spare)<=1e-9*dt,"Unresolved growth times")
    return {durations,power:durations.reduce((s,t,k)=>s+t*mean[k],0)/dt}
  }
  const a=extreme(order),b=extreme(order.reverse())
  const predicted=Math.max(a.power,Math.min(b.power,target))
  const f=b.power>a.power?(predicted-a.power)/(b.power-a.power):0
  return {predicted,range:[a.power,Math.max(a.power,b.power)],
    seconds_per_tick:a.durations.map((x,k)=>x+f*(b.durations[k]-x))}
}

function deposition({source,kind,instrument,specimen,base,layer,quantum_nm:h,
  max_tick:M,rate_nm_s:rate,rate_model="constant",frames,delta_chi2},end) {
  const named=s=>typeof s==='string'&&s.trim()
  const positive=x=>Number.isFinite(x)&&x>0
  check([source,instrument,specimen].every(named)&&['synthetic','measured'].includes(kind)&&
    Array.isArray(base.layers)&&layer.n!==undefined&&layer.thickness_nm===undefined&&
    positive(h)&&Number.isInteger(M)&&M>=1&&M<=20000&&Number.isFinite(M*h)&&
    Number.isFinite(delta_chi2)&&delta_chi2>=0&&Array.isArray(rate)&&rate.length===2&&
    rate.every(Number.isFinite)&&rate[0]>=0&&rate[1]>=rate[0]&&
    Array.isArray(frames)&&frames.length>0&&frames.length*(M+1)<=500000,
    'Check provenance, top layer, grid, rate and frame budget')
  const variable=rate_model==="tickwise"
  check(rate_model==="constant"||variable&&rate[0]>0&&Number.isFinite(h/rate[0]),"Tickwise model requires positive finite rates")
  const ticks=Array.from({length:M+1},(_,i)=>i)
  const stack=j=>({...base,layers:[{...layer,thickness_nm:j*h},...base.layers]})
  const ids=new Set(),tables=new Map()
  let work=0,transitions=0
  const integrals=new Map()
  const rows=frames.map(({time_s:t,observations:obs},i)=>{
    const start=i?frames[i-1].time_s:0
    check(Number.isFinite(t)&&t>start&&Array.isArray(obs)&&obs.some(o=>o.split==='fit'),
      'Use increasing positive frame times with fit data')
    const [lo,hi]=[Math.max(variable?1:0,Math.ceil((t-start)*rate[0]/h-1e-10)),Math.floor((t-start)*rate[1]/h+1e-10)]
    const fit=[],windows=new Map()
    let profile
    const integrated=[]
    for(const o of obs) {
      check(named(o.id)&&!ids.has(o.id)&&positive(o.sigma)&&Number.isFinite(o.value)&&
        ['fit','holdout'].includes(o.split)&&Array.isArray(o.samples)&&o.samples.length,
        'Use unique readings, positive sigma and fit or holdout split')
      ids.add(o.id)
      const window=o.window_s
      if(window!==undefined)check(Array.isArray(window)&&window.length===2&&window.every(Number.isFinite)&&
        start<=window[0]&&window[0]<window[1]&&window[1]<=t,"Shutter outside growth interval")
      if(o.split!=='fit'&&window===undefined) {
        work+=o.samples.length*(1+base.layers.length+(base.back_layers?.length??0))
        check(work<=5e5,'Reduce holdout budget')
        continue
      }
      const key=JSON.stringify([o.quantity,o.samples])
      if(!tables.has(key)) {
        work+=(M+1)*o.samples.length*(1+base.layers.length+(base.back_layers?.length??0))
        check(work<=5e5,'Reduce spectral kernel or layer budget')
        tables.set(key,ticks.map(j=>predict(stack(j),o)))
      }
      const values=tables.get(key)
      if(window!==undefined) {
        if(variable) {
          check(o.split==="fit"&&integrated.length<2&&window[0]===start&&window[1]===t,
            "Use one or two full-frame integrated fits and instantaneous checks for tickwise growth")
          integrated.push([o,values])
          fit.push([o,values])
          continue
        }
        if(!integrals.has(key))integrals.set(key,exposure(values))
        const mean=integrals.get(key),[a,b]=window.map(x=>(x-start)/(t-start))
        windows.set(o,(u,v)=>mean(u+(v-u)*a,u+(v-u)*b))
      }
      if(o.split==='fit')fit.push([o,values])
    }
    if(variable){
      check(integrated.length,"Tickwise growth requires integrated data per frame")
      const [o,values]=integrated[0]
      if(integrated.length===1){
        profile=(u,v)=>dwell(values,u,v,t-start,h,rate,o.value)
        windows.set(o,(u,v)=>profile(u,v).predicted)
      }else{
        const paired=require("./pairDwell.cjs")
        let last
        profile=(u,v)=>{
          if(last?.u!==u||last.v!==v)last={u,v,result:paired(integrated,u,v,t-start,h,rate)}
          return last.result
        }
        integrated.forEach(([obs],d)=>windows.set(obs,(u,v)=>profile(u,v).predictions[d]))
      }
    }
    if(fit.some(([o])=>windows.has(o))) {
      transitions+=(i?M+1:1)*Math.max(0,Math.min(M,hi)-lo+1)*(fit.length+(variable?Math.min(hi,M)*(integrated.length===2?8:1):0))
      check(transitions<=2e6,"Reduce exposure transitions")
      const score=(u,v)=>fit.reduce((s,[o,values])=>{
        const power=windows.has(o)?windows.get(o)(u,v):values[v]
        return s+((power-o.value)/o.sigma)**2
      },0)
      return {lo,hi,score,windows,profile,first:i===0,paired:integrated.length===2}
    }
    const local=ticks.map(j=>fit.reduce((s,[o,v])=>s+((v[j]-o.value)/o.sigma)**2,0))
    check(local.every(Number.isFinite),'Unresolved residual')
    return {lo,hi,local,windows}
  })
  if(rows.some(r=>r.lo>r.hi))return {status:'no_grid_path',source,quantum_nm:h}
  let cost=ticks.map(j=>j?Infinity:0)
  for(const row of rows) {
    const move=row.score?edges(cost,row):step(cost,row.lo,row.hi)
    row.prev=move.prev
    cost=row.cost=row.score?move.value:move.value.map((v,j)=>v+row.local[j])
  }
  if(end==='costs')return {cost}
  if(end!==undefined)cost=cost.map((v,i)=>i===end?v:Infinity)
  const best=Math.min(...cost)
  if(!Number.isFinite(best)) return {status:'no_grid_path',source,quantum_nm:h}
  // Suffix cost excludes the current observation. Reversal turns successors
  // into predecessors. A retained tick occurs on some complete path.
  let tail=ticks.map(k=>end===undefined||k===end?0:Infinity),j=cost.indexOf(best),holdout_chi2=0,held=0
  const pad=rows.some(r=>r.paired)?1e-8*(frames.length+best+delta_chi2)/(1-1e-8):0
  const path=[]
  for(let i=rows.length-1;i>=0;i--) {
    const {time_s,observations}=frames[i],row=rows[i]
    const allowed=ticks.filter(k=>row.cost[k]+tail[k]<=best+delta_chi2+pad+1e-10*(1+best))
    const readings=observations.map(o=>{
      const gate=row.windows.get(o)
      const predicted=gate?gate(row.prev[j],j):predict(stack(j),o),z=(predicted-o.value)/o.sigma
      if(o.split==='holdout'){held++;holdout_chi2+=z*z}
      let supported
      if(variable&&o.split==="holdout"){
        work+=allowed.length*o.samples.length*(1+base.layers.length+(base.back_layers?.length??0))
        check(work<=5e5,"Reduce endpoint holdout grid")
        const candidates=allowed.map(v=>predict(stack(v),o))
        supported={range:[Math.min(...candidates),Math.max(...candidates)],
          closest_abs_z:Math.min(...candidates.map(v=>Math.abs((v-o.value)/o.sigma)))}
      }
      return {id:o.id,split:o.split,predicted,z,...(supported?{supported}:{}),...(gate?{window_s:o.window_s}:{})}
    })
    const dt=time_s-(i?frames[i-1].time_s:0)
    path.push({...(row.profile?{profile:row.profile(row.prev[j],j)}:{}),time_s,tick:j,thickness_nm:j*h,rate_nm_s:(j-row.prev[j])*h/dt,
      possible_ticks_nm:bands(allowed,h),readings})
    j=row.prev[j]
    tail=row.score?edges(tail,row,true).value:step(tail.map((v,k)=>v+row.local[k]).reverse(),row.lo,row.hi).value.reverse()
  }
  path.reverse()
  return {source,kind,instrument,specimen,...(variable?{rate_model}:{}),status:'grid_solution',path,chi2:best,
    holdout_chi2:held?holdout_chi2:null,final_stack:stack(path.at(-1).tick),
    ...(pad?{projection_pad_chi2:pad}:{}),kernel_count:tables.size,quantum_nm:h,max_tick:M,delta_chi2}
}

module.exports=q=>deposition(q)
module.exports.terminal=deposition
