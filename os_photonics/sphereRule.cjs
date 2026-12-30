'use strict'
// Minimum weighted displacement Newton steps on the six independent
// even moments through degree six in a cubically symmetric sphere.
module.exports=function fit(cells,R,mass){
  const offset=R-.5
  const sites=cells.map(c=>({v:c.point.map(x=>(x-offset)/R),w:c.fill/mass}))
  for(let step=0;step<=24;step++){
    const b=[3/5,3/7,9/35,1/3,1/7,1/5],A=b.map(()=>b.map(()=>0))
    for(const site of sites){
      const {v,w}=site,r=v.reduce((s,x)=>s+x*x,0)
      const weight=Math.min(1,R*(1-r))
      b[0]-=w*r
      b[1]-=w*r*r
      const v4=v.reduce((s,x)=>s+x**4,0)
      b[2]-=w*v4
      if(!(weight>0))throw Error('Invalid sphere moment iterate')
      b[3]-=w*r**3
      b[4]-=w*v.reduce((s,x)=>s+x**6,0)
      b[5]-=w*r*v4
      site.weight=weight
      site.g=v.map(x=>[2*x,4*r*x,4*x**3,6*r*r*x,6*x**5,2*x*v4+4*r*x**3])
      for(const g of site.g)for(let i=0;i<6;i++)for(let j=0;j<6;j++)
        A[i][j]+=w*weight*g[i]*g[j]
    }
    if(Math.hypot(...b)<1e-13){
      let maxShift=0
      sites.forEach(({v},i)=>{
        const c=cells[i]
        maxShift=Math.max(maxShift,R*Math.hypot(...v.map((x,j)=>x-(c.point[j]-offset)/R)))
        c.point=v.map(x=>x*R+offset)
        if(!(Math.hypot(...v)<1&&c.point.every((x,j)=>Math.abs(x-c.ijk[j])<.5)))
          throw Error('Sixth moment site outside cell')
      })
      return {steps:step,max_shift_pitch:maxShift,residual:b}
    }
    for(let i=0;i<6;i++){
      const p=A[i][i]
      if(!(p>1e-10))throw Error('Singular sixth moment system')
      b[i]/=p
      for(let j=0;j<6;j++)A[i][j]/=p
      for(let j=0;j<6;j++)if(j!==i){
        const a=A[j][i]
        b[j]-=a*b[i]
        for(let l=0;l<6;l++)A[j][l]-=a*A[i][l]
      }
    }
    for(const {v,weight,g} of sites)for(let i=0;i<3;i++)
      v[i]+=weight*g[i].reduce((s,x,j)=>s+x*b[j],0)
  }
  throw Error('Sixth moments unresolved')
}
