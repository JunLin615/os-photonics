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
