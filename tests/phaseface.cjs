"use strict"
const solve=require("../os_photonics/phaseface.cjs")
const q=require("../os_photonics/examples.cjs").phaseface
function near(a,b){if(!(Math.abs(a-b)<2e-12))throw Error(a+" != "+b)}
const {vertices,triangles}=q.receiver_uv
// Separable full pupil. Exercise exact cancellation, near coincidence,
// the small-phase switch and multiple wraps in both coordinates.
const sinc=x=>x?Math.sin(Math.PI*x)/(Math.PI*x):1
for(const f of [0,.00000001,.039,.041,.7,1,3,53.7])for(const g of [0,-1,.2]){
  const opd_nm=vertices.map(([u,v])=>633*(f*u+g*v+.125))
  for(const {order:[m,n],amplitude:[re,im]} of solve({...q,opd_nm}).modes){
    const p=Math.PI*(f-m+g-n+.25),a=sinc(f-m)*sinc(g-n)
    near(re,a*Math.cos(p));near(im,a*Math.sin(p))
  }
}
const flat=vertices.map(()=>0)
const partial=solve({...q,opd_nm:flat,receiver_uv:{vertices,triangles:triangles.slice(0,3)}})
near(partial.modes[0].power,.64)
near(partial.modes[0].full_power_interval[0],.36)
near(partial.modes[0].full_power_interval[1],1)
for(const arg of [{orders:[[0,0],[0,0]]},{opd_nm:[0]}, {orders:[[.1,2]]}]){
  let rejected=false
  try{solve({...q,...arg})}catch{rejected=true}
  if(!rejected)throw Error("invalid input")
}

// Tilt in waves f=t. Exact spatial overlap sinc(t). Independent
// composite Simpson integration checks the time rule and port sign.
const moving={"receiver_uv":{"vertices":[[0,0],[1,0],[1,1],[0,1],[0.4,0.6]],"triangles":[[0,1,4],[1,2,4],[2,3,4],[3,0,4]]},"wavelength_nm":633,"opd_nm":[[0,0,0,0,0],[-633,633,633,-633,-126.59999999999997]],"orders":[[0,0]],"source":"synthetic","exposure":{"times_s":[0,2],"window_s":[0,2],"clock":"synthetic","theta_rad":0,"rate_e_s":1000,"interpolation":"linear"}}
for(const start of [0,1]){
  const result=solve({...moving,exposure:{...moving.exposure,window_s:[start,2]}})
  const m=result.modes[0]
  let a=0,p=0
  const N=4096
  for(let i=0;i<=N;i++){
    const s=sinc(start+(2-start)*i/N)
    const w=(i===0||i===N?1:i%2?4:2)/(3*N)
    a+=w*s;p+=w*s*s
  }
  near(a,m.mean_amplitude[0]);near(p,m.mean_power)
  near(m.expected_e[0]/(1000*(2-start)),(1+p+2*a)/4)
  near((m.expected_e[0]+m.expected_e[1]+m.rejected_e)/(1000*(2-start)),1)
  if(!(result.time_error_bound<3e-12))throw Error("quadrature")
}
for(const patch of [{window_s:[-1,1]},{interpolation:"unknown"}]){
  if(solve({...moving,exposure:{...moving.exposure,...patch}}).status!=="unresolved")
    throw Error("unknown trajectory")
}
const piston=solve({...moving,opd_nm:[flat,flat.map(()=>633)]}).modes[0]
near(piston.mean_power,1)
near(piston.mean_amplitude[0],0)
near(piston.mean_amplitude[1],0)

const twist={"receiver_uv":{"vertices":[[0,0],[1,0],[1,1],[0,1]],"cells":[[0,1,2,3]]},"wavelength_nm":633,"opd_nm":[[0,0,0,0],[0,0,12,0]],"orders":[[0,0]],"source":"synthetic","exposure":{"times_s":[0,2],"window_s":[0,2],"clock":"synthetic","theta_rad":0,"rate_e_s":1000,"interpolation":"linear"}}
const response=solve(twist).modes[0]
// Moment E[(uvt)^k] and E[((uv-u'v')t)^k] for unit-square exposure.
let re=0,im=0,power=0,w=1
for(let k=0;k<=14;k++){
  const a=w/(k+1)**3
  if(k%2)im+=a
  else{
    re+=a
    let d=0,bin=1
    for(let j=0;j<=k;j++){
      d+=(-1)**j*bin/((1+j)*(1+k-j))**2
      bin*=(k-j)/(j+1)
    }
    power+=w*d/(k+1)
  }
  w*=2*Math.PI*12/633/(k+1)*(k%2?-1:1)
}
near(response.mean_amplitude[0],re);near(response.mean_amplitude[1],im)
near(response.mean_power,power)
for(const cells of [[[1,2,3,0]],[[0,1,2,3],[0,1,2,3]]]){
  let rejected=false
  try{solve({...twist,receiver_uv:{...twist.receiver_uv,cells}})}catch{rejected=true}
  if(!rejected)throw Error("cell orientation or overlap")
}
const rectangle=solve({...q,receiver_uv:twist.receiver_uv,opd_nm:[0,633,633,0]})
near(rectangle.modes[1].power,1)
near(rectangle.modes[0].power,0)

const matched={"receiver_uv":{"vertices":[[0,0],[1,0],[1,1],[0,1]],"cells":[[0,1,2,3]],"intensity":[0,1,1,0]},"wavelength_nm":633,"opd_nm":[[0,0,0,0],[0,12,12,0],[0,-12,-12,0]],"orders":[[0,0]],"source":"synthetic","exposure":{"times_s":[0,0.001,0.003],"window_s":[0.0005,0.002],"clock":"synthetic","theta_rad":1.5707963267948966,"rate_e_s":1000000,"interpolation":"linear"}}
const second=solve(matched).modes[0]
near(second.mean_power,.9996716522694711)
near(second.expected_e[0]/1500,715.162994723038/1500)
// I=uv, phase=2 pi (u+v). Each normalized factor is -i/pi.
for(const level of [1e-200,1,1e200]){
  const r=solve({...matched,exposure:undefined,opd_nm:[0,633,1266,633],
    receiver_uv:{...matched.receiver_uv,intensity:[0,0,level,0]}})
  near(r.modes[0].amplitude[0],-1/Math.PI**2)
  near(r.modes[0].amplitude[1],0)
}
for(const arg of [{orders:[[0,0],[1,0]]},...[[0,0,0,0],[-1,1,1,0]].map(intensity=>
  ({receiver_uv:{...matched.receiver_uv,intensity}}))]){
  let rejected=false
  try{solve({...matched,...arg})}catch{rejected=true}
  if(!rejected)throw Error("matched projection")
}
