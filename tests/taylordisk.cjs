"use strict"
const solve=require("../os_photonics/bandbound.cjs")
const film=require("../os_photonics/film.cjs")
const check=x=>{if(!x)throw Error("thermal oxide transmission jet")}
const base={method:"taylor",angle_deg:0,range_nm:[500,650],polarization:"s",
  stack:{substrate_n:1,layers:[{n:2,thickness_nm:150}]},max_intervals:48,tolerance:1e-7}
const receiver={power_W_nm:{source:"slope",rows:[[500,1],[545,3],[650,1]]},
  quantum_efficiency:{source:"falling",rows:[[500,.9],[650,.2]]}}
const profile={source:"triangle",rows:[[500,0],[545,1],[650,0]]}
for(const item of [{},{receiver},{response_weight:profile}]){
  const r=solve({...base,...item})
  let signal=0,weight=0
  for(const c of r.intervals){
    const [a,b]=c.range_nm
    let x=0,y=0
    for(let j=0;j<512;j++){
      const w=a+(b-a)*(j+.5)/512
      const h=w<545?(w-500)/45:(650-w)/105
      const density=item.receiver?w*(1+2*h)*(.9-.7*(w-500)/150):item.response_weight?h:1
      const T=1/(1+.5625*Math.sin(600*Math.PI/w)**2)
      check(T>=c.min&&T<=c.max)
      x+=density*T
      y+=density
    }
    check(x/y>=c.average[0]-1e-7&&x/y<=c.average[1]+1e-7)
    signal+=x*(b-a)
    weight+=y*(b-a)
  }
  check(r.mean_T[0]<signal/weight&&r.mean_T[1]>signal/weight)
}
// Interior samples for absorbing and evanescent layers. No step
// may straddle the interpolation knot.
for(const polarization of ["s","p"]){
  const stack={incident_n:1.5,substrate_n:1.6,layers:[
    {n:{source:"test",samples:[[500,2,.1],[535,1.5,0],[650,1.6,.03]]},thickness_nm:240},
    {n:1,thickness_nm:80}]}
  const r=solve({...base,polarization,stack,angle_deg:52})
  for(const {range_nm:[a,b],min,max} of r.intervals){
    check(b<=535||a>=535)
    for(let i=0;i<=8;i++){
      const {T}=film({...stack,angle_deg:52,polarization,wavelength_nm:a+(b-a)*i/8})
      check(T>=min-1e-12&&T<=max+1e-12)
    }
  }
}

// Airy fringe spans both signs of dT/dd. A common scale cannot
// realize the pointwise minima at all wavelengths simultaneously.
const ranged=solve({...base,scale_range:[.997,1.005],layer_radius_nm:[.05],max_intervals:128})
const local=ranged.intervals.reduce((s,c)=>s+c.weight*c.average[0],0)
check(ranged.mean_T[0]>local+.0005)
for(const scale of [.997,1,1.005])for(const offset of [-.05,0,.05]){
  const phase=4*Math.PI*(150*scale+offset)
  let mean=0
  for(const {range_nm:[a,b],min,max,average,weight} of ranged.intervals){
    let sum=0
    for(let i=0;i<128;i++){
      const T=1/(1+.5625*Math.sin(phase/(a+(b-a)*(i+.5)/128))**2)
      check(T>=min&&T<=max)
      sum+=T/128
    }
    check(sum>=average[0]&&sum<=average[1])
    mean+=weight*sum
  }
  check(mean>=ranged.mean_T[0]&&mean<=ranged.mean_T[1])
}

// The angular shift moves the two channels to opposite slopes.
const mix=solve({method:"taylor",stack:base.stack,scale_range:[.997,1.003],range_nm:[549,551],
  channels:[0,60].map(angle_deg=>({weight:1,polarization:'s',angle_deg})),max_intervals:24,tolerance:1e-6})
check(mix.channel_gain>.0025&&mix.independent_upper-mix.mean_T[1]>.0025)
for(const D of [.997,.998,.999,1,1.001,1.002,1.003]){
  let mean=0
  for(const sine2 of [0,.75]){
    const q=Math.sqrt(4-sine2),Y=q/Math.sqrt(1-sine2)
    for(let i=0;i<1000;i++){
      const phase=2*Math.PI*150*D*q/(549+(i+.5)/500)
      mean+=.0005/(1+((Y-1/Y)*Math.sin(phase)/2)**2)
    }
  }
  check(mean>=mix.mean_T[0]&&mean<=mix.mean_T[1])
}

// Per-layer boundary flux vs global A jet, and reflected electrons.
const absorbing={...base,stack:{substrate_n:1.5,layers:[
  {n:[2,.07],thickness_nm:120},{n:1.3,thickness_nm:65}]},
  channels:[{angle_deg:30,polarization:"s",weight:2},{angle_deg:50,polarization:"p",weight:1}],
  scale_range:[.999,1.001]}
delete absorbing.angle_deg
delete absorbing.polarization
for(const quantity of ["R","A"]){
  const r=solve({...absorbing,quantity})
  check(!("mean_T" in r))
  for(const D of [.999,1,1.001]){
    let mean=0
    for(const c of absorbing.channels){
      const layers=absorbing.stack.layers.map(l=>({...l,thickness_nm:l.thickness_nm*D}))
      for(let i=0;i<500;i++){
        const response=film({...c,substrate_n:1.5,layers,wavelength_nm:500+.3*(i+.5)})
        mean+=response[quantity]*c.weight/1500
      }
    }
    check(mean>=r["mean_"+quantity][0]&&mean<=r["mean_"+quantity][1])
  }
}
const reflected=solve({...absorbing,quantity:"R",receiver})
check(!("transmitted_e_s" in reflected)&&reflected.reflected_e_s[0]===reflected.mean_R[0]*reflected.unfiltered_e_s)
let failed=false
try{solve({...absorbing,quantity:"A",receiver})}catch{failed=true}
check(failed)

// Splitting a homogeneous absorbing film does not change its exterior
// fields. The power at the internal cut must include standing-wave flux.
const slab={...base,quantity:"A",range_nm:[549.99,550.01],angle_deg:51,
  stack:{substrate_n:1,layers:[{n:[2,.13],thickness_nm:52},{n:[2,.13],thickness_nm:72}]}}
for(const polarization of ["s","p"]){
  const c={...slab,polarization}
  const total=solve(c).midpoint_A
  const spans=[[0,1],[1,2]].map(layer_span=>solve({...c,layer_span}))
  check(Math.abs(total-spans[0].midpoint_A-spans[1].midpoint_A)<1e-7)
  for(const row of spans)check(row.mean_A[1]-row.mean_A[0]<1e-6)
}
for(const layer_span of [[0,0],[-1,1],[1,3],[0,.5]]){
  let rejected=false
  try{solve({...slab,layer_span})}catch{rejected=true}
  check(rejected)
}

// Signed range through normal incidence and a range through Brewster.
// Both admittances in the output power normalization depend on angle.
for(const polarization of ["s","p"])for(const angle_range_deg of [[-5,3],[55,58]]){
  const r=solve({...base,stack:{substrate_n:1.5},polarization,angle_range_deg,
    angle_deg:angle_range_deg[0],max_intervals:2})
  for(let i=0;i<=120;i++){
    const a=(angle_range_deg[0]+i*(angle_range_deg[1]-angle_range_deg[0])/120)*Math.PI/180
    const y=Math.cos(a),x=Math.sqrt(2.25-Math.sin(a)**2)
    const rho=polarization==="s"?(y-x)/(y+x):(2.25*y-x)/(2.25*y+x)
    const T=1-rho*rho
    check(r.mean_T[0]<=T&&T<=r.mean_T[1])
  }
}
for(const quantity of ["R","A","T"]){
  const c={...slab,quantity,angle_range_deg:[50.8,51.1],scale_range:[.999,1.001],polarization:"p"}
  if(quantity==="A")c.layer_span=[1,2]
  const r=solve(c)
  for(const angle_deg of [50.8,50.9,51.1])for(const D of [.999,1,1.001]){
    const layers=c.stack.layers.map(l=>({...l,thickness_nm:l.thickness_nm*D}))
    const response=film({layers,angle_deg,polarization:"p",wavelength_nm:550,substrate_n:1})
    const value=quantity==="A"?response.fields[1].A:response[quantity]
    const panel=r.intervals.find(p=>p.range_nm[0]<=550&&p.range_nm[1]>=550)
    check(panel.min<=value&&value<=panel.max)
  }
}

// Independent pointwise n,k perturbations. Clip extinction at zero.
const index_error={source:"synthetic",radii_nk:[[.001,.002],[.003,.005]]}
const driftStack={...slab.stack,layers:[slab.stack.layers[0],{n:1.25,thickness_nm:72}]}
for(const polarization of ["s","p"])for(const quantity of ["T","R","A"]){
  const q={...slab,stack:driftStack,quantity,polarization,index_error,max_intervals:4}
  const r=solve(q)
  for(let j=0;j<16;j++){
    const layers=driftStack.layers.map((l,i)=>{
      const [n,k]=i?[1.25,0]:[2,.13]
      const [dn,dk]=index_error.radii_nk[i]
      return {...l,n:[n+(j&(1<<2*i)?dn:-dn),Math.max(0,k+(j&(2<<2*i)?dk:-dk))]}
    })
    for(const panel of r.intervals){
      const power=film({layers,substrate_n:1,angle_deg:51,polarization,wavelength_nm:panel.range_nm[0]})
      check(panel.min<=power[quantity]&&power[quantity]<=panel.max)
    }
  }
}
for(const radii_nk of [[[2,0],[0,0]],[[0,-1],[0,0]],[[0,0]]]){
  let rejected=false
  try{solve({...slab,index_error:{source:"synthetic",radii_nk}})}catch{rejected=true}
  check(rejected)
}
