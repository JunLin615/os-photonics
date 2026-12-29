'use strict'
const solve=require('../os_photonics/oblique.cjs')
const focus=require('../os_photonics/crystalfocus.cjs')
const film=require('../os_photonics/film.cjs')
const examples=require('../os_photonics/examples.cjs')
const q={"wavelength_nm":532,"substrate_n":1.52,"angle_deg":40,"layers":[{"principal_axes":[[0.8,0.6,0],[-0.36,0.48,0.8],[0.48,-0.64,0.6]],"principal_n":[[1.7,0.03],1.5,[1.6,0.01]],"thickness_nm":200}],"excitation":{"source":"synthetic","jones":[[0.7071067811865476,0],[0,0.7071067811865476]],"intervals":32}}
function close(a,b,t=1e-10) {
  if(Array.isArray(a))return a.forEach((v,i)=>close(v,b[i],t))
  if(!(Math.abs(a-b)<t))throw Error('Crystal mismatch '+a+' '+b)
}
const a=solve(q),l=q.layers[0],v=q.excitation
const b=solve({...q,excitation:{...v,jones:[v.jones[0],[0,-Math.SQRT1_2]]}})
close(a.profile.A+b.profile.A,a.A[0]+a.A[1])
if(Math.abs(a.profile.A-b.profile.A)<.001)throw Error('Missing interference')
const g=a.profile.layers[0]
close(g.volume_error,0,2e-8)
if(Math.abs(g.depth_change)<10*Math.abs(g.volume_error))throw Error('Refine depth')
const axes=[[1,0,0],[0,1,0],[0,0,1]]
const aligned={...l,principal_axes:axes}
const normal=solve({...q,layers:[aligned],angle_deg:0})
for(let i=0;i<2;i++) {
  const n=l.principal_n[i]
  const scalar=film({wavelength_nm:532,substrate_n:1.52,polarization:'s',
    layers:[{n,thickness_nm:l.thickness_nm}]})
  close(normal.r[i][i],scalar.r)
  close(normal.t[i][i],scalar.t)
}
const table={source:'synthetic',samples:[[500,1.6,0],[564,1.8,0]]}
const h=Math.SQRT1_2
const layer={principal_axes:[[h,h,0],[-h,h,0],[0,0,1]],principal_n:[table,1.4,1.4],thickness_nm:420}
const original=examples.crystalfocus
const same=focus({...original,stack:{layers:[layer]}})
close(same.samples[0].e_v_m,focus(original).samples[0].e_v_m)
if(same.sources[0][0]!=='synthetic')throw Error('Lost source')
let rejected=false
try {solve({...q,layers:[{...l,principal_axes:[axes[0],...axes.slice(0,2)]}]})}
catch(e){rejected=/orthonormal/.test(e.message)}
if(!rejected)throw Error('Bad axes accepted')
