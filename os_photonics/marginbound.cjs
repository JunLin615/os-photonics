'use strict'
const design=require('./design.cjs')
const configure=require('./stackdisk.cjs')
const affine=require('./affine.cjs')
const indexAt=require('./materials.cjs').indexAt
const check=(v,msg)=>{if(!v)throw Error(msg)}
const midpoint=([a,b])=>a+(b-a)/2
function compile(stack,row) {
  const {wavelength_nm:w,angle_deg:a,polarization:p,coherence=stack.coherence}=row
  const plate=stack.substrate_thickness_nm!==undefined
  const {media,thickness,bounds}=configure(plate?{...stack,coherence}:stack,affine)
  const indices=media.map(m=>{
    const [v,k]=indexAt(m,w)
    check(k===0,'Require transparent layers')
    return v
  })
  const sx=indices[0]*Math.sin(a*Math.PI/180)
  const q=indices.map(n=>Math.sqrt((n-sx)*(n+sx)))
  check(q.every((v,i)=>v>1e-5*indices[i]),'Require propagating layers')
  const Y=q.map((v,i)=>Math.log(p==='s'?v:indices[i]**2/v))
  const interfaces=Y.slice(1).map((v,i)=>Array(2).fill((Y[i]-v)/2))
  const K=thickness.map((_,i)=>4*Math.PI*q[i+1]/w)
  return box=>{
    const [l,h]=box[0]
    const phases=thickness.map((d,i)=>{
      const j=plate&&i>=stack.layers.length?i:i+1
      const [u,v]=plate&&i===stack.layers.length?[0,0]:box[j]
      return [(d*l+u)*K[i],(d*h+v)*K[i],(v-u)*K[i]/2,d*(h-l)*K[i]/2]
    })
    return bounds(interfaces,phases)
  }
}

module.exports=function marginbound({source,stack,targets,allowed_materials,layer_radius_nm:r,
  scale_range:f=[1,1],max_boxes=1024,tolerance=.001}) {
  const all=stack.layers.concat(stack.back_layers??[])
  check(Array.isArray(r)&&r.length===all.length&&r.every(x=>Number.isFinite(x)&&x>=0)&&
    Array.isArray(f)&&f.length===2&&f.every(Number.isFinite)&&f[0]>0&&f[1]>=f[0]&&
    Number.isInteger(max_boxes)&&max_boxes>0&&max_boxes<=16384&&Number.isFinite(tolerance)&&
    tolerance>0,'Expected layer radii, scale interval and positive search controls')
  check(targets.reduce((s,t)=>s+t.samples.length,0)*max_boxes*(all.length+1)<=1e6,
    'Reduce process scan budget')
  const start=[f,...r.map(v=>[-v,v])]
  const scenario=([scale,...delta_nm],id)=>({id,relative:scale-1,delta_nm})
  const audit=scenarios=>design({source,targets,allowed_materials,scenarios,
    candidates:[{id:'design',stack}]}).evaluated[0]
  const endpoints=[0,1].map(i=>scenario(start.map(b=>b[i]),'end'+i))
  check(audit(endpoints).process_compatible,'Outside manufacturing limits')
  const goals=targets.map(t=>{
    check(t.quantity!=='A','Use R or T')
    const total=t.samples.reduce((s,v)=>s+v.weight,0)
    const rows=t.samples.map(row=>({range:compile(stack,row),weight:row.weight/total}))
    return {t,rows}
  })
  const size=[Math.max(...all.map(l=>l.thickness_nm),1),...r.map(()=>1)]
  let smallest=null,visited=0
  function observe(x) {
    const trial=scenario(x,'point')
    const metrics=audit([trial]).cases[1].metrics
    check(metrics,'Infeasible sampled process')
    for(const v of metrics)if(!smallest||v.weighted_margin<smallest.score)
      smallest={score:v.weighted_margin,target:v.id,scale:x[0],delta_nm:trial.delta_nm}
    return Math.min(...metrics.map(m=>m.weighted_margin))
  }
  for(let i=0;i<2;i++)observe(start.map(b=>b[i]))
  function enclose(box,parent=-Infinity) {
    visited++
    const sample=observe(box.map(midpoint))
    let lower=Infinity
    for(const {t,rows} of goals) {
      const sign=t.direction==='max'?1:-1
      let min=Infinity,mean=0
      for(const row of rows) {
        const [a,b]=row.range(box)
        const [lo,hi]=t.quantity==='R'?[a,b]:[1-b,1-a]
        const value=sign*t.weight*((sign>0?lo:hi)-t.limit)
        min=Math.min(min,value)
        mean+=value*row.weight
      }
      lower=Math.min(lower,t.reduction==='mean'?mean:min)
    }
    lower=Math.max(parent,lower)
    check(lower<=sample+1e-9,'Score outside enclosure')
    return {box,lower}
  }
  const queue=[enclose(start)]
  while(visited+2<=max_boxes&&smallest.score-queue[0].lower>tolerance) {
    const {box,lower}=queue[0]
    const width=box.map(([l,h],i)=>(h-l)*size[i])
    const j=width.indexOf(Math.max(...width)),mid=midpoint(box[j])
    if(!(box[j][0]<mid&&mid<box[j][1])) break
    queue.shift()
    for(const span of [[box[j][0],mid],[mid,box[j][1]]]) {
      const child=box.slice()
      child[j]=span
      const next=enclose(child,lower)
      let a=0,b=queue.length
      while(a<b) {
        const c=(a+b)>>1
        if(queue[c].lower<=next.lower)a=c+1
        else b=c
      }
      queue.splice(a,0,next)
    }
  }
  const {box:[scale,...delta_nm],lower}=queue[0]
  return {source,visited,leaves:queue.length,minimum_margin:[lower,smallest.score],
    witness:smallest,weakest_box:{scale,delta_nm},
    decision:lower>1e-10?'pass':smallest.score< -1e-10?'fail':'unresolved',
    status:smallest.score-lower<=tolerance?'bounded':'unresolved'}
}

module.exports.compile=compile
