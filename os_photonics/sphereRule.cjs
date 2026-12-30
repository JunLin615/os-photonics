'use strict'
// Minimum weighted displacement Newton steps on the independent
// even moments through degree six or eight in a cubically symmetric sphere.
module.exports=function fit(cells,R,mass,eighth=false){
  const offset=R-.5
  const sites=cells.map(c=>({v:c.point.map(x=>(x-offset)/R),w:c.fill/mass}))
  for(let step=0;step<=24;step++){
    const b=[3/5,3/7,9/35,1/3,1/7,1/5]
    if(eighth)b.push(3/11,1/11,9/77,9/55)
    const A=b.map(()=>b.map(()=>0))
    for(const site of sites){
      const {v,w}=site,r=v.reduce((s,x)=>s+x*x,0)
      const weight=Math.min(1,R*(1-r))**(eighth&&R%1===0?1.5:1)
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
      if(eighth){
        const v6=v.reduce((s,x)=>s+x**6,0)
        b[6]-=w*r**4
        b[7]-=w*v.reduce((s,x)=>s+x**8,0)
        b[8]-=w*r*v6
        b[9]-=w*r*r*v4
        v.forEach((x,i)=>site.g[i].push(8*x*r**3,8*x**7,2*x*v6+6*r*x**5,
                                       4*x*r*v4+4*r*r*x**3))
      }
      for(const g of site.g)for(let i=0;i<b.length;i++)for(let j=0;j<b.length;j++)
        A[i][j]+=w*weight*g[i]*g[j]
    }
    if(Math.hypot(...b)<1e-13){
      let maxShift=0
      sites.forEach(({v},i)=>{
        const c=cells[i]
        maxShift=Math.max(maxShift,R*Math.hypot(...v.map((x,j)=>x-(c.point[j]-offset)/R)))
        c.point=v.map(x=>x*R+offset)
        if(!(Math.hypot(...v)<1&&c.point.every((x,j)=>Math.abs(x-c.ijk[j])<.5)))
          throw Error('Sphere moment site outside cell')
      })
      return {steps:step,max_shift_pitch:maxShift,residual:b}
    }
    for(let i=0;i<b.length;i++){
      const p=A[i][i]
      if(!(p>1e-10))throw Error('Singular sphere moment system')
      b[i]/=p
      for(let j=0;j<b.length;j++)A[i][j]/=p
      for(let j=0;j<b.length;j++)if(j!==i){
        const a=A[j][i]
        b[j]-=a*b[i]
        for(let l=0;l<b.length;l++)A[j][l]-=a*A[i][l]
      }
    }
    for(const {v,weight,g} of sites)for(let i=0;i<3;i++)
      v[i]+=weight*g[i].reduce((s,x,j)=>s+x*b[j],0)
  }
  throw Error('Sphere moments unresolved')
}
