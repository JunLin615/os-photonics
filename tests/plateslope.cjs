'use strict'
const compile=require('../os_photonics/plateslope.cjs')
const backside=require('../os_photonics/backside.cjs')
const design=require('../os_photonics/design.cjs')
const refine=require('../os_photonics/refine.cjs')
function check(ok) {if(!ok)throw Error('plate gradient')}
const d=[61,77,101,92]
const layer=(n,i)=>({n,thickness_nm:d[i],bounds_nm:[30,150]})
const stack={substrate_n:1.6,substrate_thickness_nm:8e5,exit_n:1.1,coherence:0,
  alpha_power_m_inv:20,layers:[layer([2,.02],0),layer(1.35,1)],
  back_layers:[layer([1.34,.01],2),layer(1.9,3)]}
for(const polarization of ['s','p']) for(const coherence of [0,.4,1])
for(const quantity of ['R','T','A']) {
  const sample={wavelength_nm:532,polarization,angle_deg:49,coherence}
  const {value,gradient}=compile(stack,sample,quantity)(d)
  function at(i,h) {
    const layers=stack.layers.concat(stack.back_layers).map((l,j)=>({...l,thickness_nm:d[j]+(i===j?h:0)}))
    return backside({...stack,...sample,layers:layers.slice(0,2),back_layers:layers.slice(2)})[quantity]
  }
  check(Math.abs(value-at(0,0))<1e-10)
  gradient.forEach((g,i)=>check(Math.abs(g-(at(i,.001)-at(i,-.001))/.002)<2e-10))
}
const target={id:'signal',quantity:'T',weight:1,limit:.94,direction:'max',reduction:'mean',
  samples:[{weight:1,polarization:'s',angle_deg:0,wavelength_nm:532}]}
const bare={substrate_n:1.5,layers:[],coherence:0,substrate_thickness_nm:1e6}
const plate={source:'synthetic',targets:[target],candidates:[{id:'plate',stack:bare}]}
const result=design(plate).evaluated[0]
check(!result.meets_limits && Math.abs(result.cases[0].metrics[0].mean-12/13)<1e-12)
const input={source:'synthetic',stack,quantum_nm:.25,max_evaluations:25,
  scenarios:[{id:'rear',delta_nm:[0,0,.1,-.1]}],
  targets:[{...target,samples:[target.samples[0],{...target.samples[0],angle_deg:48,coherence:.7}]}]}
const run=refine(input)
check(run.quantized.ticks.length===4 && run.quantized.stack.back_layers.length===2)
check(run.quantized.training.binding.score>run.initial.binding.score)


// Check coupling through the rear reflection and variance separately
// from direct film loss. Include a matched attenuator below 1-P resolution.
for(const polarization of ['s','p']) for(const coherence of [0,.4,1]){
  const sample={wavelength_nm:532,polarization,angle_deg:49,coherence}
  for(const [front,rear,alpha] of [[1e-18,0,0],[0,1e-18,0],[0,0,1e-15]]){
    const weak={...stack,alpha_power_m_inv:alpha,
      layers:[layer([2,front],0),layer(1.35,1)],
      back_layers:[layer([1.34,rear],2),layer(1.9,3)]}
    const {value,gradient}=compile(weak,sample,'A')(d)
    const at=(i,h)=>{
      const layers=weak.layers.concat(weak.back_layers).map((l,j)=>({...l,thickness_nm:d[j]+(i===j?h:0)}))
      return backside({...weak,...sample,layers:layers.slice(0,2),back_layers:layers.slice(2)}).A
    }
    check(value>0&&Math.abs(value/at(0,0)-1)<1e-11)
    gradient.forEach((v,i)=>check(Math.abs(v-(at(i,.001)-at(i,-.001))/.002)<1e-9*value))
  }
}
