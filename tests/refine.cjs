'use strict'
const slope=require('../os_photonics/slope.cjs')
const film=require('../os_photonics/film.cjs')
const refine=require('../os_photonics/refine.cjs')
const input=require('../os_photonics/examples.cjs').refine
function check(test) { if (!test) throw Error('thickness search regression') }
const d=[72,110,96]
const stack={substrate_n:1.6,layers:d.map((thickness_nm,i)=>({thickness_nm,n:[2.1,1.4,1.9][i]}))}
for (const polarization of ['s','p']) {
  const sample={wavelength_nm:532,angle_deg:47,polarization}
  const {R,gradient}=slope(stack,sample)(d)
  check(Math.abs(R-film({...stack,...sample}).R)<1e-12)
  gradient.forEach((v,i)=>{
    const at=h=>film({...sample,...stack,layers:stack.layers.map((l,j)=>
      ({...l,thickness_nm:d[j]+(i===j?h:0)}))}).R
    check(Math.abs(v-(at(0.001)-at(-0.001))/0.002)<1e-10)
  })
}
const a=refine(input)
check(a.quantized.stack.layers[0].thickness_nm===66.5)
check(a.training.binding.score>a.initial.binding.score)
const b=refine({...input,holdout_targets:[{...input.targets[0],direction:'min'}]})
check(a.quantized.ticks[0]===b.quantized.ticks[0])
const lower={...input.stack.layers[0],bounds_nm:[79.2,100]}
const c=refine({...input,stack:{...input.stack,layers:[lower]},scenarios:[{id:'thin',relative:-0.01}]})
check(c.quantized.stack.layers[0].thickness_nm===80)

for (const memory of [1,8]) {
  const output=refine({...input,memory})
  check(output.quantized.ticks[0]===266)
  check(output.training.binding.score>=output.initial.binding.score)
}
