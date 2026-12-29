'use strict'
const solve=require('../os_photonics/marginbound.cjs')
const design=require('../os_photonics/design.cjs')
const q=require('../os_photonics/examples.cjs').marginbound
const check=x=>{if(!x)throw Error('Bad margin enclosure')}
const a=solve(q)
check(a.decision==='pass'&&a.minimum_margin[0]>.15269&&a.minimum_margin[1]<.15272)
const trial={"source":"two matching endpoints","stack":{"substrate_n":1,"layers":[{"n":2,"thickness_nm":150,"bounds_nm":[75,225]}]},"targets":[{"id":"mirror","quantity":"R","direction":"max","weight":1,"limit":0.2,"reduction":"mean","samples":[{"weight":1,"polarization":"s","wavelength_nm":600,"angle_deg":0}]}],"layer_radius_nm":[75]}
trial.stack.layers[0].thickness_nm=145
trial.stack.layers[0].bounds_nm[0]=70
const b=solve({...trial,max_boxes:40})
check(b.decision==='fail'&&b.witness.score<-.199&&b.witness.delta_nm[0]>0)
const plate={...trial.stack,substrate_n:1.5,substrate_thickness_nm:1e6,
  back_layers:[{n:1.3,thickness_nm:112,bounds_nm:[80,140]}],coherence:0}
const box={...trial,stack:plate,scale_range:[.99,1.01],layer_radius_nm:[4,6],
  targets:[{...trial.targets[0],quantity:'T',direction:'min',reduction:'worst'}]}
const audit=solve(box)
for(const relative of [-.01,0,.01])for(const x of [-4,0,4])for(const y of [-6,0,6]) {
  const v=design({...box,candidates:[{id:'trial',stack:plate}],
    scenarios:[{id:'point',relative,delta_nm:[x,y]}]}).evaluated[0]
  check(audit.minimum_margin[0]<=v.binding.score+1e-10)
}
