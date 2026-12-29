'use strict'
const compile=require('../os_photonics/lossslope.cjs')
const film=require('../os_photonics/film.cjs')
const refine=require('../os_photonics/refine.cjs')
const fit=require('../os_photonics/oscfit.cjs')
const example=require('../os_photonics/examples.cjs')
const material=fit(example.oscfit).material
function check(test) {if(!test) throw Error('complex gradient')}
for(const polarization of ['s','p']) for(const quantity of ['R','T','A'])
for(const middle of [1,material,[1.3,.7]]) {
  const d=[73,99,62]
  const stack={incident_n:1.6,substrate_n:1.5,layers:[material,middle,1.8].map(n=>({n}))}
  const sample={wavelength_nm:532,angle_deg:49,polarization}
  const {value,gradient}=compile(stack,sample,quantity)(d)
  const at=(i,h)=>film({...stack,...sample,layers:stack.layers.map((l,j)=>({
    ...l,thickness_nm:d[j]+(j===i?h:0)}))})[quantity]
  check(Math.abs(value-at(0,0))<1e-12)
  gradient.forEach((v,i)=>check(Math.abs(v-(at(i,.001)-at(i,-.001))/.002)<2e-10))
}
const stack={substrate_n:1.5,layers:[{n:material,thickness_nm:120,bounds_nm:[80,160]},
  {n:1.3,thickness_nm:70,bounds_nm:[40,150]}]}
const samples=[532,570].map(wavelength_nm=>({wavelength_nm,angle_deg:42,polarization:'p',weight:1}))
const targets=[{id:'T',quantity:'T',limit:.8,direction:'max',weight:1,reduction:'mean',samples},
  {id:'A',quantity:'A',limit:.06,direction:'min',weight:1,reduction:'worst',samples}]
const request={...example.refine,stack,targets,scenarios:[{id:'thick',relative:.01}]}
const result=refine(request)
check(result.quantized.training.binding.score>result.initial.binding.score+.005)
