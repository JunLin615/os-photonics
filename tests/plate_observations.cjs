'use strict'
const ellipsometry=require('../os_photonics/ellipsometry.cjs')
const film=require('../os_photonics/film.cjs')
const calibrate=require('../os_photonics/calibrate.cjs')
function check(ok) {if(!ok) throw Error('plate observations')}
const sample={wavelength_nm:532,angle_deg:51}
const stack={layers:[{n:[1.8,.01],thickness_nm:60}],substrate_n:1.5,
  substrate_thickness_nm:1240,back_layers:[{n:1.23,thickness_nm:97}]}
for (const coherence of [0,.55,1]) {
  const request={reference:'tangential',stack:{...stack,coherence},samples:[sample]}
  const {samples:[p]}=ellipsometry(request)
  const N=coherence===1?1:128
  const q=Math.sqrt(1.5**2-Math.sin(sample.angle_deg*Math.PI/180)**2)
  let a=0,b=0,re=0,im=0
  for(let j=0;j<N;j++) {
    // Sweep a coherent spacer through a round trip in a single film solve.
    const thickness_nm=1240+sample.wavelength_nm*j/(2*q*N)
    const layers=[...stack.layers,{n:1.5,thickness_nm},...stack.back_layers]
    const run=polarization=>film({...sample,layers,polarization,substrate_n:1}).r
    const [x,y]=run('p'),[u,v]=run('s')
    const weight=N===1?1:(1-coherence**2)/(1+coherence**2-2*coherence*Math.cos(2*Math.PI*j/N))/N
    a+=weight*(x*x+y*y)
    b+=weight*(u*u+v*v)
    re+=weight*(x*u+y*v)
    im+=weight*(y*u-x*v)
  }
  check(Math.hypot(a-p.Rp,b-p.Rs,re-p.cross_ps[0],im-p.cross_ps[1])<1e-12)
  check(coherence===1?Math.abs(p.degree-1)<1e-10:p.degree<.99999&&p.rho===null)
  const ray=ellipsometry({...request,reference:'ray'}).samples[0]
  check(Math.abs(Math.abs(ray.delta_deg-p.delta_deg)-180)<1e-10)
}
const bare={layers:[],substrate_n:1.5,substrate_thickness_nm:1e6,coherence:0}
const observation={kind:'synthetic',source:'Airy',specimen:'plate',instrument:'ideal',id:'one',
  split:'fit',quantity:'T',value:12/13,sigma:.001,
  samples:[{wavelength_nm:532,angle_deg:0,polarization:'s',weight:1}]}
const result=calibrate({candidates:[{layers:[],substrate_n:1.5},bare],observations:[observation],delta_chi2:1})
check(result.retained.length===1&&result.retained[0]===1)

const obs={id:'psi',source:'synthetic',kind:'synthetic',instrument:'ideal',specimen:'plate',
  split:'fit',reference:'tangential',psi_deg:18.09646,sigma_psi_deg:.01}
const req={stack:{...stack,coherence:.55},reference:'tangential',samples:[{...sample,observation:obs}]}
let rejected=false
try {ellipsometry(req)} catch(e) {rejected=e.message.includes('coherency')}
check(rejected)
req.samples[0].observable='coherency'
check(ellipsometry(req).fit_score<1e-6)
