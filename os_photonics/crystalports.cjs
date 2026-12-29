"use strict"
const solve=require("./oblique.cjs")
const multiport=require("./multiport.cjs")
const circuit=require("./circuit.cjs")
const channels=["front_x","front_y","rear_x","rear_y"]
const scale=(z,s)=>z.map(v=>v*s)
const turn=([x,y,z])=>[x,-y,-z]
function reverse(l){
  if(l.bias_axis)return {...l,bias_axis:turn(l.bias_axis)}
  if(l.principal_axes)return {...l,principal_axes:l.principal_axes.map(turn)}
  return {...l,axis:turn(l.axis)}
}
const flip=l=>l.bias_axis?{...l,bias_axis:scale(l.bias_axis,-1)}:l
const deg=Math.PI/180

// Rotate the frame by pi about x for incidence from the rear. Transform
// both incident and outgoing amplitudes back to fixed laboratory x,y.
function matrix(wavelength_nm,angle_deg,a,b,layers){
  const k=a*Math.sin(angle_deg*deg)
  if(!(Math.abs(k)<b))throw Error("Two propagating media required")
  const rear=Math.asin(k/b)/deg
  const front=solve({wavelength_nm,angle_deg,incident_n:a,substrate_n:b,layers})
  const back=solve({wavelength_nm,angle_deg:rear,incident_n:b,substrate_n:a,
    layers:layers.slice().reverse().map(reverse)})
  const Y=[a,b].flatMap(n=>{
    const q=Math.sqrt(n*n-k*k)
    return [n*n/q,q]
  })
  const S=channels.map((_,i)=>channels.map((_,j)=>{
    const side=j<2?front:back
    const block=(i<2)===(j<2)?side.r:side.t
    const sign=j>=2&&i%2!==j%2?-1:1
    return scale(block[i%2][j%2],sign*Math.sqrt(Y[i]/Y[j]))
  }))
  return {S,rear_angle_deg:rear,kx_over_k0:k}
}

module.exports=function crystalports({source,wavelength_nm:w,angle_deg:t=0,incident_n:a=1,
    substrate_n:b,layers=[],mirror_gap_nm:g}){
  const direct=matrix(w,t,a,b,layers)
  const {S,kx_over_k0:k}=direct
  const transpose=matrix(w,-t,a,b,layers.map(flip)).S
  const residual=S.flatMap((row,i)=>row.map(([x,y],j)=>
    Math.hypot(x-transpose[j][i][0],y-transpose[j][i][1])))
  const trials=channels.map((_,j)=>({incident:channels.map((_,i)=>[Number(i===j),0]),
    outgoing:S.map(row=>row[j])}))
  const d=layers.reduce((s,l)=>s+l.thickness_nm,0)
  const component={source,wavelength_nm:w,reference_planes_nm:[0,0,d,d],channels,S}
  const audit=multiport({source,wavelength_nm:w,channels,trials})
  const output={...direct,component,passive:audit.passive,max_power_gain:audit.max_power_gain,
    fixed_k_asymmetry:audit.reciprocity_error,onsager_error:Math.max(...residual)}
  if(g!==undefined){
    if(!(Number.isFinite(g)&&g>=0))throw Error("Use nonnegative mirror_gap_nm")
    const phase=2*Math.PI*g*Math.sqrt(b*b-k*k)/w
    const mirror={source:"ideal PEC",channels:["mx","my"],reference_planes_nm:[d+g,d+g],
      S:[[[-1,0],[0,0]],[[0,0],[-1,0]]]}
    const links=mirror.channels.map((c,i)=>({source:"uniform gap",channels:[channels[i+2],c],
      through:[Math.cos(phase),Math.sin(phase)]}))
    output.return_port=circuit({wavelength_nm:w,components:[component,mirror],links})
  }
  return output
}
