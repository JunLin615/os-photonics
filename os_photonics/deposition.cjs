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

function deposition({source,kind,instrument,specimen,base,layer,quantum_nm:h,
  max_tick:M,rate_nm_s:rate,frames,delta_chi2},end) {
  const named=s=>typeof s==='string'&&s.trim()
  const positive=x=>Number.isFinite(x)&&x>0
  check([source,instrument,specimen].every(named)&&['synthetic','measured'].includes(kind)&&
    Array.isArray(base.layers)&&layer.n!==undefined&&layer.thickness_nm===undefined&&
    positive(h)&&Number.isInteger(M)&&M>=1&&M<=20000&&Number.isFinite(M*h)&&
    Number.isFinite(delta_chi2)&&delta_chi2>=0&&Array.isArray(rate)&&rate.length===2&&
    rate.every(Number.isFinite)&&rate[0]>=0&&rate[1]>=rate[0]&&
    Array.isArray(frames)&&frames.length>0&&frames.length*(M+1)<=500000,
    'Check provenance, top layer, grid, rate and frame budget')
  const ticks=Array.from({length:M+1},(_,i)=>i)
  const stack=j=>({...base,layers:[{...layer,thickness_nm:j*h},...base.layers]})
  const ids=new Set(),tables=new Map()
  let work=0
  const rows=frames.map(({time_s:t,observations:obs},i)=>{
    const start=i?frames[i-1].time_s:0
    check(Number.isFinite(t)&&t>start&&Array.isArray(obs)&&obs.some(o=>o.split==='fit'),
      'Use increasing positive frame times with fit data')
    const [lo,hi]=[Math.ceil((t-start)*rate[0]/h-1e-10),Math.floor((t-start)*rate[1]/h+1e-10)]
    const fit=[]
    for(const o of obs) {
      check(named(o.id)&&!ids.has(o.id)&&positive(o.sigma)&&Number.isFinite(o.value)&&
        ['fit','holdout'].includes(o.split)&&Array.isArray(o.samples)&&o.samples.length,
        'Use unique readings, positive sigma and fit or holdout split')
      ids.add(o.id)
      if(o.split!=='fit') {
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
      fit.push([o,tables.get(key)])
    }
    const local=ticks.map(j=>fit.reduce((s,[o,v])=>s+((v[j]-o.value)/o.sigma)**2,0))
    check(local.every(Number.isFinite),'Unresolved residual')
    return {lo,hi,local}
  })
  if(rows.some(r=>r.lo>r.hi))return {status:'no_grid_path',source,quantum_nm:h}
  let cost=ticks.map(j=>j?Infinity:0)
  for(const row of rows) {
    const move=step(cost,row.lo,row.hi)
    row.prev=move.prev
    cost=row.cost=move.value.map((v,j)=>v+row.local[j])
  }
  if(end==='costs')return {cost}
  if(end!==undefined)cost=cost.map((v,i)=>i===end?v:Infinity)
  const best=Math.min(...cost)
  if(!Number.isFinite(best)) return {status:'no_grid_path',source,quantum_nm:h}
  // Suffix cost excludes the current observation. Reversal turns successors
  // into predecessors. A retained tick occurs on some complete path.
  let tail=ticks.map(k=>end===undefined||k===end?0:Infinity),j=cost.indexOf(best),holdout_chi2=0,held=0
  const path=[]
  for(let i=rows.length-1;i>=0;i--) {
    const {time_s,observations}=frames[i],row=rows[i]
    const allowed=ticks.filter(k=>row.cost[k]+tail[k]<=best+delta_chi2+1e-10*(1+best))
    const readings=observations.map(o=>{
      const predicted=predict(stack(j),o),z=(predicted-o.value)/o.sigma
      if(o.split==='holdout'){held++;holdout_chi2+=z*z}
      return {id:o.id,split:o.split,predicted,z}
    })
    const dt=time_s-(i?frames[i-1].time_s:0)
    path.push({time_s,tick:j,thickness_nm:j*h,rate_nm_s:(j-row.prev[j])*h/dt,
      possible_ticks_nm:bands(allowed,h),readings})
    j=row.prev[j]
    tail=step(tail.map((v,k)=>v+row.local[k]).reverse(),row.lo,row.hi).value.reverse()
  }
  path.reverse()
  return {source,kind,instrument,specimen,status:'grid_solution',path,chi2:best,
    holdout_chi2:held?holdout_chi2:null,final_stack:stack(path.at(-1).tick),
    kernel_count:tables.size,quantum_nm:h,max_tick:M,delta_chi2}
}

module.exports=q=>deposition(q)
module.exports.terminal=deposition
