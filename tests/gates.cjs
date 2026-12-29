'use strict'
const gate=require("../os_photonics/gates.cjs")
const pulse=require("../os_photonics/pulse.cjs")
const polar=require("../os_photonics/polarpulse.cjs")
const near=(x,y)=>{if(!(Math.abs(x-y)<1e-11))throw Error("gate "+x+" expected "+y)}
const o=[1,0],z=[0,0],stack={substrate_n:1,layers:[]}
const q={omega0_rad_fs:3,domega_rad_fs:Math.PI/20,gates_fs:[[-5,5],[5,15],[0,10],[-20,20]]}
const a=pulse({...q,stack:{...stack,polarization:"p"},amplitudes:[o,z,o]})
near(a.transmitted.gates[0].energy_J_m,.5+1/Math.PI)
near(a.transmitted.gates[1].energy_J_m,.5-1/Math.PI)
near(a.incident.gates[1].incoherent_J_m,.5)
near(a.transmitted.gates[3].energy_J_m,2)
const b=polar({...q,solver:"anisotropic",stack,amplitudes:[[o,z],[z,z],[z,o]]})
const s=b.transmitted.gates[2].stokes_J_m
near(s[0],.5)
near(s[1],0)
near(s[2],0)
near(s[3],1/Math.PI)
near(b.transmitted.gates[3].stokes_J_m[3],0)
const flip=gate([[z,o],[z,z],[o,z]],40,[[0,10]],true)
near(flip[0].stokes_J_m[3],-1/Math.PI)
for(const bad of [[],[[0,0]],[[-21,0]],[[10,25]]]){
  let failed=false
  try{gate([z,o],40,bad)}catch{failed=true}
  if(!failed)throw Error("invalid gate")
}
