'use strict'
const solve=require("../os_photonics/pupilheat.cjs")
const q={"task":"pupilheat","source":"synthetic","origin_m":[2e-7,2e-7,0],"axes_bench":[[1,0,0],[0,1,0],[0,0,1]],"device":{"wavelength_nm":500,"dx_nm":400,"dy_nm":400,"ex":[[[1,0],[0,0],[-1,0],[0,0]],[[0,0],[1,0],[0,0],[-1,0]],[[-1,0],[0,0],[1,0],[0,0]],[[0,0],[-1,0],[0,0],[1,0]]],"ey":[[[1,0],[0,0],[-1,0],[0,0]],[[0,0],[1,0],[0,0],[-1,0]],[[-1,0],[0,0],[1,0],[0,0]],[[0,0],[-1,0],[0,0],[1,0]]],"substrate_n":1.5,"layers":[{"n":[2,0.3],"thickness_nm":80}]},"diagonal":"02"}
function near(a,b){if(!(Math.abs(a-b)<1e-11))throw Error(a+" != "+b)}
// Two TE orders (+1,-1) and (-1,+1) share their entire depth profile.
// Their normalized absorbed intensity is 1+cos(4 pi (u-v)).
for(const diagonal of ["02","13"])for(const subdivisions of [1,3,8]){
  const r=solve({...q,diagonal,subdivisions})
  const m=diagonal==="02"?1/3+1/(8*Math.PI**2):1/3-1/(16*Math.PI**2)
  r.continuous.nodal_power_W.forEach((p,i)=>{
    near(p/r.heat.total_W,i%2===Number(diagonal==="13")?m:.5-m)
  })
}
// Relative phase tests the signed first moment and half-pixel origin.
const ramp=[1,0,-1,0].map((v,i)=>[v,[0,1,0,-1][i]])
for(const sign of [-1,1]){
  const ey=[ramp.map(([x,y])=>[1+sign*y,0])]
  const ex=[ramp.map(()=>[0,0])]
  const r=solve({...q,device:{...q.device,ex,ey},subdivisions:8})
  const {points_m,power_W,total_W}=r.heat
  const m=power_W.reduce((s,p,i)=>s+p*points_m[i][0],0)/total_W
  near(r.continuous.centroid_m[0]/1.6e-6,m/1.6e-6)
}

const period={...q,diagonal:undefined}
for(const [diagonal,triangles] of [["02",[[0,1,2],[0,2,3]]],["13",[[0,1,3],[1,2,3]]]]){
  const v=solve({...period,receiver_uv:{vertices:[[0,0],[1,0],[1,1],[0,1]],triangles}})
  const ref=solve({...q,diagonal})
  v.continuous.nodal_power_W.forEach((w,i)=>near(w/ref.continuous.nodal_power_W[i],1))
}
const vertices=[[.06,.01],[.63,.02],[.13,.58]]
const r=solve({...period,receiver_uv:{vertices,triangles:[[0,1,2]]}})
if(r.continuous.status!=="incomplete")throw Error("missing region")
// Composite four-point Gauss in two parameters of the triangle.
const weights=[.34785484513745385,.6521451548625461,.6521451548625461,.34785484513745385]
const nodes=[-.8611363115940526,-.3399810435848563,.3399810435848563,.8611363115940526]
const samples=Array.from({length:32},(_,i)=>[(Math.floor(i/4)+(1+nodes[i%4])/2)/8,weights[i%4]/16])
const values=[0,0,0],mixed=[0,0,0],squares=[0,0,0]
for(const [s,a] of samples)for(const [t,b] of samples){
  const h=[(1-s)*(1-t),s,(1-s)*t]
  const d=vertices.reduce((p,[x,y],i)=>p+h[i]*(x-y),0)
  const jac=(1-s)*(.57*.57-.01*.07)
  const f=jac*(1+Math.cos(4*Math.PI*d))
  h.forEach((v,i)=>{values[i]+=v*a*b*f;mixed[i]+=v*h[(i+1)%3]*a*b*f;squares[i]+=v*v*a*b*f})
}
r.continuous.nodal_power_W.forEach((v,i)=>{
  if(Math.abs(v/r.heat.total_W-values[i])>1e-9)throw Error("triangle quadrature")
})
near(r.continuous.unmapped_W/r.heat.total_W+r.continuous.mapped_W/r.heat.total_W,1)
for(const triangles of [[[0,2,1]],[[0,1,2],[0,1,2]]]){
  let refused=false
  try{solve({...period,receiver_uv:{vertices,triangles}})}catch{refused=true}
  if(!refused)throw Error("mesh orientation or overlap")
}

r.continuous.edge_products_W.forEach(([i,j,p])=>{
  if(Math.abs(p/r.heat.total_W-mixed[i])>1e-9)throw Error("mixed moments")
})
r.continuous.diagonal_W.forEach((p,i)=>{
  if(Math.abs(p/r.heat.total_W-squares[i])>1e-9)throw Error("squares")
})
const uniform=solve({...require("../os_photonics/examples.cjs").pupilheat,
  receiver_uv:{vertices:[[0,0],[1,0],[0,1]],triangles:[[0,1,2]]}}).continuous
uniform.edge_products_W.forEach(([i,j,p])=>near(p/uniform.mapped_W,1/12))
uniform.diagonal_W.forEach(p=>near(p/uniform.mapped_W,1/6))

const receiver_uv={vertices:[[0,0],[1,0],[1,1],[0,1]],triangles:[[0,1,2],[0,2,3]]}
const cut=(temperature_K,limit_K,error_K=0)=>solve({...period,receiver_uv,
  thermal_cut:{temperature_K,limit_K,error_K,source:"synthetic"}})
for(const d of [.125,.4,.9]){
  const a=cut([300,301,300,299],300+d,.05)
  for(const [i,key] of ["lower","nominal","upper"].entries()){
    const x=d+.05*(1-i),k=4*Math.PI
    const {area,power_W}=a.thermal_cut[key]
    near(area,(1-x)**2/2)
    near(power_W/a.heat.total_W,area+(Math.cos(k*x)-1)/k**2-(1-x)*Math.sin(k*x)/k)
  }
  const b=cut([300,299,300,301],300-d)
  near((a.thermal_cut.nominal.power_W+b.thermal_cut.nominal.power_W)/a.heat.total_W,1)
}
const flat=cut([300,300,300,300],300,.1)
near(flat.thermal_cut.lower.area,0)
near(flat.thermal_cut.nominal.power_W/flat.heat.total_W,1)
near(cut([300,301,300,300],301).thermal_cut.nominal.area,0)
for(const args of [[[300],300],[[300,300,300,300],300,-1]]){
  let rejected=false
  try{cut(...args)}catch{rejected=true}
  if(!rejected)throw Error("invalid nodal data")
}
