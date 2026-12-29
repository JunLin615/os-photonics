"use strict"
const mesh=require("./triorder.cjs")
const tau=2*Math.PI
function segment(a,b){
  const d=(b-a)/2,s=d?Math.sin(d)/d:1,m=(a+b)/2
  return [s*Math.cos(m),s*Math.sin(m)]
}
// Average of exp(i phase) for affine phase on a uniform simplex.
function mean(phases){
  const [a,b,c]=phases.sort((x,y)=>x-y)
  if(c-a>.25){
    const [u,v]=segment(a,b),[x,y]=segment(b,c)
    return [2*(y-v)/(c-a),2*(u-x)/(c-a)]
  }
  // Center at the middle vertex. Complete homogeneous polynomials
  // in the other two offsets give the integrated Taylor coefficients.
  const x=a-b,y=c-b
  let prev=0,h=1,w=1,re=1,im=0
  for(let n=1;n<=14;n++){
    const next=(x+y)*h-x*y*prev
    prev=h;h=next
    w/=n+2
    const t=(n%4>=2?-1:1)*w*h
    if(n%2)im+=t
    else re+=t
  }
  return [Math.cos(b)*re-Math.sin(b)*im,Math.sin(b)*re+Math.cos(b)*im]
}
// Average the affine vertical phase exactly. At fixed height the phase
// slope across the cell lies between its bottom and top edge slopes.
function weightedSegment(a,b,I,u){
  if(!I)return segment(a,b)
  const low=(1-u)*I[0]+u*I[1],high=(1-u)*I[3]+u*I[2]
  const d=(b-a)/2,m=(a+b)/2,s=d?Math.sin(d)/d:1
  const odd=Math.abs(d)<.01?d*(1/3-d*d*(1/30-d*d/840)):(s-Math.cos(d))/d
  const x=s*(low+high)/2,y=odd*(high-low)/2
  return [x*Math.cos(m)-y*Math.sin(m),x*Math.sin(m)+y*Math.cos(m)]
}
function bilinear([a,b,c,d],budget,I){
  const span=Math.max(Math.abs(b-a),Math.abs(c-d))
  const parts=Math.max(1,Math.ceil(span/(I ? .125 : .25)))
  budget.remaining-=4*parts
  if(budget.remaining<0)throw Error("Reduce bilinear phase span or order count")
  let x=0,y=0
  for(let j=0;j<parts;j++)for(let k=0;k<4;k++){
    const u=(j+(1+points[k])/2)/parts
    const [re,im]=weightedSegment(a+(b-a)*u,d+(c-d)*u,I,u)
    const w=weights[k]/(2*parts)
    x+=w*re;y+=w*im
  }
  return [x,y]
}
function project({receiver_uv,wavelength_nm,opd_nm,orders,source},budget){
  const {vertices,area}=mesh(receiver_uv)
  if(typeof source!=="string"||!source.trim()||!Number.isFinite(wavelength_nm)||wavelength_nm<=0||
    !Array.isArray(opd_nm)||opd_nm.length!==vertices.length||
    !opd_nm.every(d=>Number.isFinite(d)&&Math.abs(d/wavelength_nm)<=1e4)||
    !Array.isArray(orders)||!orders.length||orders.length>1024||
    !orders.every(o=>Array.isArray(o)&&o.length===2&&o.every(i=>Number.isInteger(i)&&Math.abs(i)<=10000))||
    new Set(orders.map(String)).size!==orders.length)throw Error("Require sourced OPD and unique integer orders")
  const I=receiver_uv.intensity
  if(I!==undefined&&(!receiver_uv.cells||area<1-1e-12||orders.length!==1||
     !Array.isArray(I)||I.length!==vertices.length||!I.every(v=>Number.isFinite(v)&&v>=0)))
    throw Error("Matched intensity needs full rectangular coverage and one receiver")
  const maximum=I?Math.max(...receiver_uv.cells.flat().map(i=>I[i])):1
  if(!maximum)throw Error("Zero intensity")
  const missing=Math.max(0,1-area)
  const modes=orders.map(([m,n])=>{
    let x=0,y=0
    let norm=0
    const phases=vertices.map(([u,v],i)=>tau*(opd_nm[i]/wavelength_nm-m*u-n*v))
    for(const ids of receiver_uv.cells??receiver_uv.triangles){
      const [[a,b],[c,d],[e,f]]=ids.map(i=>vertices[i])
      const w=((c-a)*(f-b)-(d-b)*(e-a))/(ids.length===4?1:2)
      const p=ids.map(i=>phases[i])
      const local=I?ids.map(i=>I[i]/maximum):null
      if(local)norm+=w*local.reduce((a,b)=>a+b,0)/4
      const [re,im]=ids.length===4?bilinear(p,budget,local):mean(p)
      x+=w*re;y+=w*im
    }
    if(I){x/=norm;y/=norm}
    const r=Math.hypot(x,y)
    return {order:[m,n],amplitude:[x,y],power:r*r,
      full_power_interval:[Math.min(1,Math.max(0,r-missing))**2,Math.min(1,r+missing)**2]}
  })
  const remaining=area-modes.reduce((s,m)=>s+m.power,0)
  if(!(remaining>=-1e-10))throw Error("Unresolved modal power balance")
  return {source,modes,covered_area:area,unselected_power:remaining}
}

const points=[-.8611363115940526,-.3399810435848563,.3399810435848563,.8611363115940526]
const weights=[.34785484513745385,.6521451548625461,.6521451548625461,.34785484513745385]
module.exports=input=>{
  const budget={remaining:2000000}
  const cells=input.receiver_uv?.cells
  if(cells!==undefined){
    const {vertices,triangles}=input.receiver_uv
    if(triangles!==undefined||!Array.isArray(cells)||!cells.length||cells.length>64||
      !Array.isArray(vertices)||!cells.every(t=>Array.isArray(t)&&t.length===4&&
        t.every(i=>Number.isInteger(i)&&Array.isArray(vertices[i]))))
      throw Error("Expected rectangular cells in place of triangles")
    const split=cells.flatMap(([a,b,c,d])=>{
      const [[u,v],[r,s],[x,y],[p,q]]=[a,b,c,d].map(i=>vertices[i])
      if(!(r>u&&s===v&&x===r&&y>v&&p===u&&q===y))throw Error("Use CCW axis-aligned cells from lower left")
      return [[a,b,c],[a,c,d]]
    })
    input={...input,receiver_uv:{...input.receiver_uv,triangles:split}}
  }
  if(input.exposure===undefined)return project(input,budget)
  const {times_s,window_s,interpolation,theta_rad,rate_e_s,clock}=input.exposure
  const {opd_nm,orders,receiver_uv,wavelength_nm,source}=input
  if(!Array.isArray(times_s)||times_s.length<2||times_s.length>4096||
     !times_s.every((t,i)=>Number.isFinite(t)&&(!i||t>times_s[i-1]))||
     !Array.isArray(window_s)||window_s.length!==2||!window_s.every(Number.isFinite)||
     typeof clock!=="string"||!clock.trim()||!Array.isArray(opd_nm)||opd_nm.length!==times_s.length||
     !Number.isFinite(theta_rad)||Math.abs(theta_rad)>1e6||!Number.isFinite(rate_e_s)||rate_e_s<=0)
    throw Error("Expected synchronized motion, shutter and electron rate")
  const [start,end]=window_s,duration=end-start,count=rate_e_s*duration
  if(!(count>0&&Number.isFinite(count)))throw Error("Invalid exposure")
  const first=project({...input,opd_nm:opd_nm[0]},budget)
  const unresolved=reason=>({status:"unresolved",reason})
  if(first.covered_area<1-1e-12)return unresolved("incomplete_pupil")
  if(start<times_s[0]||end>times_s[times_s.length-1])return unresolved("time_coverage")
  if(interpolation!=="linear")return unresolved("unknown_motion")
  const size=receiver_uv.vertices.length
  if(!opd_nm.every(row=>Array.isArray(row)&&row.length===size&&
     row.every(v=>Number.isFinite(v)&&Math.abs(v/wavelength_nm)<=1e4)))
    throw Error("Require a signed optical path per vertex and time")
  const modes=orders.map(order=>({order,mean_amplitude:[0,0],mean_power:0}))
  let evaluations=0,bound=0
  for(let i=1;i<times_s.length;i++){
    const t=times_s[i-1],u=times_s[i],a=Math.max(start,t),b=Math.min(end,u)
    if(b<=a)continue
    if(!Number.isFinite(u-t))throw Error("Rebase clock")
    const left=opd_nm[i-1],right=opd_nm[i]
    const changes=left.map((d,j)=>tau*(right[j]/wavelength_nm-d/wavelength_nm))
    // Frequencies of amplitude and power are vertex phase rates and
    // pairwise differences, respectively. Barycentric weights are positive.
    const span=(Math.max(0,...changes)-Math.min(0,...changes))*((b-a)/(u-t))
    const parts=Math.max(1,Math.ceil(span/.5))
    evaluations+=parts*4
    if(evaluations*(orders.length*receiver_uv.triangles.length+size+receiver_uv.triangles.length**2)>2e6)
      return unresolved("quadrature_budget")
    const fraction=(b-a)/duration
    bound+=fraction*24**4/(9*40320**3)*(span/parts)**8
    for(let j=0;j<parts;j++)points.forEach((x,k)=>{
      const s=((a-t)+(b-a)*((j+(1+x)/2)/parts))/(u-t)
      const row=left.map((d,h)=>(1-s)*d+s*right[h])
      const w=weights[k]*fraction/(2*parts)
      project({...input,opd_nm:row},budget).modes.forEach(({amplitude:[re,im],power},h)=>{
        modes[h].mean_amplitude[0]+=w*re
        modes[h].mean_amplitude[1]+=w*im
        modes[h].mean_power+=w*power
      })
    })
  }
  for(const m of modes){
    const [x,y]=m.mean_amplitude
    const cross=x*Math.cos(theta_rad)-y*Math.sin(theta_rad)
    m.expected_e=[1,-1].map(sign=>count*(1+m.mean_power+sign*2*cross)/4)
    m.rejected_e=count*(1-m.mean_power)/2
  }
  return {status:"integrated",source,clock,window_s,modes,evaluations,time_error_bound:bound}
}
