"use strict"
const {exitSpectrum}=require("./crossed.cjs")
const {indexAt}=require("./materials.cjs")
const integrate=require("./wavebeat.cjs")
const tau=2*Math.PI
const grid=(size,fn)=>Array.from({length:size},(_,y)=>Array.from({length:size},(_,x)=>fn(x,y)))
module.exports=function crossedbeat({source,clock,device,lines,window_s,z_nm=0,depth_nm,rectangle_nm,phase_span_rad}){
  const {period_nm:px,period_y_nm:py=px,incident_n:ni=1,substrate_n:ns=1,
    harmonics:H=1,layers,...rest}=device
  const size=2*H+1
  const allowed=["indices","thickness_nm","shift_x_nm","shift_y_nm","extra_doublings","factorization"]
  if(!Number.isInteger(H)||H<1||H>3||!Array.isArray(lines)||lines.length<1||lines.length>8||
    lines.length*(layers?.length??1)*size**6>150000||
    Object.keys(rest).some(k=>!allowed.includes(k)))throw Error("Require a bounded normal crossed device")
  const data=[],cell_m2=px*py*1e-18
  for(const {wavelength_nm:w,power_W:P,phase_rad:phase,polarization,...extra} of lines){
    if(!["x","y"].includes(polarization)||!Number.isFinite(P)||P<=0||!Number.isFinite(phase)||
      Math.abs(phase)>1e7||Object.keys(extra).length)throw Error("Use x or y, positive cell watts and radians")
    const sample=layer=>({...layer,indices:layer.indices.map(row=>row.map(n=>indexAt(n,w)))})
    const caseW=layers?{...device,layers:layers.map(sample)}:sample(device)
    const {orders,T}=exitSpectrum({...caseW,wavelength_nm:w},polarization==="x"?0:1)
    const E=Math.sqrt(2*376.730313*P/(ni*cell_m2))
    function reconstruct(all){
      function component(name){
        return grid(size,(x,y)=>{
          let real=0,imag=0
          for(const o of orders)if(all||o.propagating){
            const t=phase+tau*(o.m*x+o.n*y)/size,c=Math.cos(t),s=Math.sin(t)
            const [a,b]=o[name]
            real+=a*c-b*s
            imag+=a*s+b*c
          }
          return [E*real,E*imag]
        })
      }
      return {wavelength_nm:w,ex:component("ex"),ey:component("ey")}
    }
    data.push({all:reconstruct(true),radiative:reconstruct(false),watts:T*P})
  }
  const base={source,clock,phase_span_rad,dx_nm:px/size,dy_nm:py/size,n:ns,z_nm,depth_nm,window_s}
  const all=data.map(d=>d.all)
  const cell=integrate({...base,lines:all})
  const expected=(window_s[1]-window_s[0])*data.reduce((s,d)=>s+d.watts,0)
  const full=rectangle_nm===undefined?cell:integrate({...base,rectangle_nm,lines:all})
  const radiative=integrate({...base,rectangle_nm,lines:data.map(d=>d.radiative)})
  const error=cell.incoherent_upper_J-expected
  const phase_error=lines.length===2?require("./beatphase.cjs")(
    full.phase_scan.coefficients_J.map((x,i)=>x-radiative.phase_scan.coefficients_J[i]),
    phase_span_rad):undefined
  return {phase_error,source,cell_m2,harmonics:H,transmission_W:data.map(d=>d.watts),
    cell_incoherent_error_J:error,full,radiative,
    neglected_J:full.upper_forward_J-radiative.upper_forward_J}
}
