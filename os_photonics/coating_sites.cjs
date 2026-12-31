'use strict'
const {label}=require('./materials.cjs')
const named=x=>typeof x==='string' && x.trim()
const check=(ok,msg)=>{if(!ok) throw new RangeError(msg)}

// Each measured or assumed map is relative to the reference deposition.
// Site weights belong to the source study. Receiver rays carry their own W.
module.exports=function sites(stack,map) {
  const models=new Map()
  if (map!==undefined) {
    const layers=stack.layers.concat(stack.back_layers??[])
    check(named(map.source) && Array.isArray(map.material_ids) &&
      map.material_ids.length===layers.length &&
      map.material_ids.every((x,i)=>named(x) && x===label(layers[i])) &&
      Array.isArray(map.points) && map.points.length,'invalid coating map or material order')
    for (const {id,x_mm,y_mm,delta_nm} of map.points) {
      check(named(id) && !models.has(id) && Number.isFinite(x_mm) && Number.isFinite(y_mm) &&
        Array.isArray(delta_nm) && delta_nm.length===layers.length &&
        delta_nm.every(Number.isFinite),'invalid or duplicate coating site')
      const local=layers.map((l,i)=>{
        const thickness_nm=l.thickness_nm+delta_nm[i]
        check(Number.isFinite(thickness_nm) && thickness_nm>=0,'invalid local coating thickness')
        return {...l,thickness_nm}
      })
      const n=stack.layers.length
      models.set(id,{...stack,layers:local.slice(0,n),
        ...(stack.back_layers===undefined?{}:{back_layers:local.slice(n)})})
    }
  }
  function get(site) {
    if (site===undefined && map===undefined) return stack
    check(models.has(site),'specify a known coating site')
    return models.get(site)
  }
  return {get,models}
}
