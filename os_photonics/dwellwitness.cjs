"use strict"
const fitPair=require("./pairDwell.cjs")
const at=require("./materials.cjs").indexAt
const predict=require("./calibrate.cjs").weightedPower

// The top film's power is a constant over an Airy denominator, or
// its complement. Bound the rear reflection amplitude by passivity.
function curvature(stack,row) {
  let sum=0,total=0
  for(const {wavelength_nm:w,angle_deg:a,polarization:p,weight} of row.samples) {
    const n0=at(stack.incident_n??1,w)[0],n1=at(stack.layers[0].n,w)[0]
    const sx=n0*Math.sin(a*Math.PI/180)
    const q=n=>Math.sqrt((n-sx)*(n+sx))
    const y=n=>p==="s"?q(n):n*n/q(n)
    const r=Math.abs(y(n0)-y(n1))/(y(n0)+y(n1)),beta=4*Math.PI*q(n1)/w
    sum+=weight*beta**2*(4*r*r+2*r)/(1-r)**2
    total+=weight
  }
  return sum/total
}

module.exports=function witness(stack,rows,fit,duration,rate,endpoint_nm,count) {
  const h=endpoint_nm/count,mean=endpoint_nm/duration
  const pad=1e-8*Math.min(mean-rate[0],rate[1]-mean)
  const fail={endpoint_nm,status:"unresolved"}
  if(!(pad>0))return fail
  function power(row,d) {
    const [first,...rest]=stack.layers
    return predict({...stack,layers:[{...first,thickness_nm:d},...rest]},row)
  }
  const channels=fit.map(row=>[{value:row.value,sigma:row.abs_error,id:row.id},
    Array.from({length:count+1},(_,i)=>power(row,i*h))])
  if(channels.length===1)channels.push(channels[0])
  let schedule
  try {
    schedule=fitPair(channels,0,count,duration,h,[rate[0]+pad,rate[1]-pad]).seconds_per_tick
  } catch(e) {
    if(!/^Unresolved/.test(e.message))throw e
    return fail
  }
  // Assign the last segment all remaining time and recheck the bounds.
  schedule[count-1]=duration-schedule.slice(0,-1).reduce((s,t)=>s+t,0)
  if(!schedule.every(t=>t>0&&h/t>=rate[0]&&h/t<=rate[1]))return fail
  const checks=fit.map((row,j)=>{
    const grid=channels[j][1]
    const value=schedule.reduce((s,t,i)=>s+t*(grid[i]+grid[i+1])/2,0)/duration
    const error=curvature(stack,row)*h*h/12+1e-10
    if(!Number.isFinite(error+value))throw Error("Unresolved optical curvature")
    return {id:row.id,value,error,inside:Math.abs(value-row.value)+error<=row.abs_error}
  })
  if(!checks.every(c=>c.inside))return {...fail,checks}
  const probes=rows.filter(r=>r.split==="probe").map(r=>({id:r.id,value:power(r,endpoint_nm)}))
  return {endpoint_nm,status:"witness",checks,probes,step_nm:h,seconds_per_tick:schedule}
}
