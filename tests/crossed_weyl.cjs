'use strict'
const assert=require('node:assert/strict')
const solve=require('../os_photonics/crossed.cjs')
const base={period_nm:180,wavelength_nm:600,substrate_n:1.5,layers:[{indices:[[1.5]],thickness_nm:40}]}
for(const x of [0,.7,1.2,1.7]){
  const out=solve({...base,incident_K:[x,0]})
  assert(!('R' in out))
  const field=side=>out.tangential_fields.find(o=>!o.m&&!o.n&&o.side===side)
  const q=n=>Math.sqrt(Math.abs(n*n-x*x))
  const phase=2*Math.PI/600*40*q(1.5)
  for(const i of [0,1]){
    const y=n=>i?q(n):n*n/q(n)
    const a=y(1),b=y(1.5)
    const [r,s]=x>1&&x<1.5?[(a*a-b*b)/(a*a+b*b),(i?1:-1)*2*a*b/(a*a+b*b)]:[(a-b)/(a+b),0]
    const [u,v]=x>1.5?[Math.exp(-phase),0]:[Math.cos(phase),Math.sin(phase)]
    for(const [side,re,im] of [['R',r,s],['T',(1+r)*u-s*v,(1+r)*v+s*u]]){
      const [real,imag]=field(side).xy_xy[i][i]
      assert(Math.hypot(real-re,imag-im)<1e-11)
    }
  }
}
assert.throws(()=>solve({...base,incident_K:[1,0]}),/grazing/)
assert.throws(()=>solve({...base,incident_K:[1.2,0],angle_deg:0}))
