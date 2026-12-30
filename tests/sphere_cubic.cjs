'use strict'
const cubic=require('../os_photonics/sphereCubic.cjs')
const run=require('../os_photonics/voxeliter.cjs')
const assert=require('node:assert/strict')
const near=(a,b,t)=>assert(Math.abs(a-b)<t,[a,b].join(' vs '))
const v=[.27,-.15,.33]
for(const k of [.25,1.42,4]){
  const sums=cubic.forms.map(()=>new Float64Array(9))
  const radial=run.quadrature(14)
  const shift=5/7
  const value=(form,w)=>form.reduce((a,[p,x,y,z])=>a+p*w[x]*w[y]*w[z],0)
    - (cubic.forms.indexOf(form)>=7?shift*w[cubic.forms.indexOf(form)-7]:0)
  for(const {mu,weight} of run.quadrature(24))for(let j=0;j<48;j++){
    const s=Math.sqrt(1-mu*mu),phi=Math.PI*j/24
    const u=[s*Math.cos(phi),s*Math.sin(phi),mu]
    const b=v.reduce((sum,x,l)=>sum+x*u[l],0)
    const length=Math.sqrt(b*b+1-Math.hypot(...v)**2)-b
    for(const node of radial){
      const r=length*(node.mu+1)/2,t=k*r
      const A=(t*t-1)*Math.cos(t)-t*Math.sin(t)
      const B=(3-t*t)*Math.cos(t)+3*t*Math.sin(t)
      const w=v.map((x,i)=>x+r*u[i])
      cubic.forms.forEach((form,h)=>{
        const dw=weight*Math.PI/24*node.weight*length/2*(value(form,w)-value(form,v))/r
        for(let m=0;m<3;m++)for(let n=0;n<3;n++)
          sums[h][3*m+n]+=dw*(A*(m===n)+B*u[m]*u[n])
      })
    }
  }
  cubic.forms.forEach((form,h)=>cubic.integral(form,v,k,k,shift).forEach((x,i)=>near(x,sums[h][i],1e-10)))
}
const sphere={radius_nm:142,n:[1.5,.01],diameter_cells:6,linear_correction:true,cubic_correction:true}
const q={sphere,wavelength_nm:532}
assert.throws(()=>run(q))
const grid=run({...q,sphere:{...sphere,match_eighth:true}})
assert.equal(grid.status,'converged')
const sites=grid.moments.map(m=>({point:m.center_nm.map(x=>x/grid.sphere.pitch_nm+2.5),fill:m.fill_fraction}))
const apply=cubic(sites,grid.sphere.pitch_nm*2*Math.PI/532,6)
const a=new Float64Array(sites.length*6),b=a.slice(),u=a.slice(),w=a.slice()
for(let i=0;i<a.length;i++){
  a[i]=Math.cos(.21*i)
  b[i]=Math.sin(.14*i)
}
apply(a,u)
apply(b,w)
near(a.reduce((s,x,i)=>s+x*w[i],0),b.reduce((s,x,i)=>s+x*u[i],0),1e-9)
for(const f of [v=>1,v=>v[0],v=>v[1]*v[2],v=>v[0]**2]){
  a.fill(0)
  u.fill(0)
  sites.forEach(({point,fill},i)=>a[6*i+2]=fill*f(point.map(x=>x-2.5)))
  apply(a,u)
  for(const x of u)near(x,0,1e-10)
}
