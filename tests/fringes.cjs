"use strict"
const solve=require("../os_photonics/fringes.cjs")
const q=require("../os_photonics/examples.cjs").fringes
const check=x=>{if(!x)throw Error("fringe assignment")}
const fit=solve(q)
check(fit.status==="outer_only"&&fit.regions_nm.length===1)
// The first line straddles a phase cut. The true common repeat
// of 300 nm and 320 nm is 4800 nm.
const wide=solve({...q,range_nm:[-5000,6000]})
check(wide.regions_nm.length===3)
wide.regions_nm.forEach(([a,b],i)=>{
  const z=450+4800*(i-1)
  check(a<=z&&z<=b&&b-a<.32)
})
check(solve({...q,range_nm:[450,450]}).regions_nm.length===1)
check(solve({...q,range_nm:[451,500]}).status==="excluded")
check(solve({...q,stationary:false}).status==="unresolved")
const [red,other]=q.channels
const unknown=solve({...q,channels:[red,{...other,zero_error_rad:Math.PI}]})
check(unknown.status==="partial"&&unknown.regions_nm.length===6)
const missing={...red,frames:red.frames.map(f=>({...f,saturated:true}))}
check(solve({...q,channels:[missing]}).status==="unresolved")
// Direct complementary outputs from the reflection path (opposite
// reference phase sign to phasefit). Include a known phase bias.
const expose=require("../os_photonics/piston.cjs")
for(const z of [-1000,-499.9,0,159.8,450,999.9]){
  const channels=q.channels.map(c=>({...c,zero_rad:-.3,frames:c.frames.map(f=>{
    const p=expose({...require("../os_photonics/examples.cjs").piston,
      history_s_nm:[[0,z],[1,z]],wavelength_nm:c.wavelength_nm,theta_rad:-.3-f.phase_rad})
    return {...f,balanced_W:2e-9*(p.fractions[0]-p.fractions[1])}
  })}))
  check(solve({...q,channels}).regions_nm.some(([a,b])=>a<=z&&z<=b))
}
