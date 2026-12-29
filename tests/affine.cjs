'use strict'
const affine=require('../os_photonics/affine.cjs')
const band=require('../os_photonics/bandbound.cjs')
function check(v) { if(!v) throw Error('Affine enclosure regression') }
const interfaces=[[.18,.181],[-.2,-.198],[.1,.102]]
const phases=[[2.1,2.15,.018,.006],[3.01,3.06,.011,.012]]
const bound=affine(interfaces,phases)
check(bound.shared&&bound.shared.every(v=>Math.abs(v)>1e-5))
for(let mask=0;mask<256;mask++) {
  const sign=i=>mask&(1<<i)?1:-1
  let x=0,y=0,limit=bound[1]
  for(let i=2;i>=0;i--) {
    if(i<2) {
      const [a,b,r,s]=phases[i]
      const angle=(a+b)/2+sign(i)*r+sign(2)*s+sign(i+3)*((b-a)/2-r-s)
      const t=x*Math.cos(angle)-y*Math.sin(angle)
      y=x*Math.sin(angle)+y*Math.cos(angle)
      x=t
      const c=bound.shared[i]
      limit-=Math.abs(c)-sign(i)*c
    }
    const u=Math.tanh(interfaces[i][(1+sign(i+5))/2])
    const D=(1+x*u)**2+(u*y)**2
    x=((x+u)*(1+u*x)+u*y*y)/D
    y=y*(1-u*u)/D
  }
  check(bound[0]<=x*x+y*y&&x*x+y*y<=limit)
}
// Brewster-admittance stationary point within a material table interval.
const film=require('../os_photonics/film.cjs')
const stack={layers:[{n:{source:'synthetic',samples:[[500,1,0],[550,1.21,0]]},
  thickness_nm:200}],substrate_n:1.5}
const box=band({stack,method:'affine',range_nm:[500,550],angle_deg:50,angle_range_deg:[48,51],
  polarization:'p',max_intervals:1})
const [row]=box.intervals
for(let w=500;w<=550;w+=2) for(const angle_deg of [48,50,51]) {
  const {T}=film({...stack,angle_deg,wavelength_nm:w,polarization:'p'})
  check(row.min<=T&&T<=row.max)
}
