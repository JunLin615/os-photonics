'use strict'
const check=(ok,msg)=>{if(!ok)throw new RangeError(msg)}
// Each disjoint thickness component has a conservative predicted range
// at each candidate setting. The larger per-setting gap separates a
// pair, and the worst component pair limits a set of observations.
module.exports=function choose({count},kept,probes) {
  check(probes.length>0&&probes.every(r=>Number.isFinite(r.abs_error)&&r.abs_error>=0)&&
    Number.isInteger(count)&&count>=1&&count<=probes.length&&count<=8,'Specify probe errors and count')
  const groups=[]
  const sorted=kept.slice().sort((a,b)=>a.thickness_nm[0]-b.thickness_nm[0])
  for(const item of sorted) {
    const [lo,hi]=item.thickness_nm
    if(!groups.length||lo>groups.at(-1).thickness_nm[1])
      groups.push({thickness_nm:[lo,hi],inside:0,rows:probes.map(()=>[Infinity,-Infinity])})
    const g=groups.at(-1)
    if(item.inside)g.inside++
    g.thickness_nm[1]=Math.max(hi,g.thickness_nm[1])
    const box=item.box
    probes.forEach((p,i)=>{
      const [a,b]=p.range(box)
      g.rows[i][0]=Math.min(g.rows[i][0],a-p.abs_error)
      g.rows[i][1]=Math.max(g.rows[i][1],b+p.abs_error)
    })
  }
  const probe_ids=probes.map(p=>p.id)
  if(groups.length<2)return {groups,probe_ids,status:'no_separated_components'}
  let sets=1
  for(let i=1;i<=count;i++)sets*=((probes.length+1-i)/i)
  if(sets*count*groups.length**2>2e6)return {groups,probe_ids,status:'budget'}
  let best=null
  function visit(chosen,start) {
    if(chosen.length<count) {
      for(let i=start;i<=probes.length-count+chosen.length;i++)visit([...chosen,i],i+1)
      return
    }
    let margin=Infinity,limiting
    for(let a=0;a<groups.length;a++)for(let b=0;b<a;b++) {
      let gap=-Infinity
      for(const i of chosen) {
        const x=groups[a].rows[i],y=groups[b].rows[i]
        gap=Math.max(gap,x[0]-y[1],y[0]-x[1])
      }
      if(gap<margin){margin=gap;limiting=[b,a]}
    }
    if(!best||margin>best.margin)best={margin,limiting,selected:chosen.map(i=>probe_ids[i])}
  }
  visit([],0)
  const separated=best.margin>1e-10
  return {groups,probe_ids,...best,selected:separated?best.selected:null,
    sets:Math.round(sets),status:separated?'separated':'inconclusive'}
}
