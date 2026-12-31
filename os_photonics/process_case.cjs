'use strict'
const {label}=require('./materials.cjs')

// The additive errors are in deposited nm, after both shared scales.
module.exports=function processCase(layers,{relative=0,material_relative={},delta_nm}) {
  if (!material_relative || typeof material_relative!=='object' ||
      Array.isArray(material_relative) || !Object.entries(material_relative).every(([k,v])=>
        k.trim() && layers.some(l=>label(l)===k) && Number.isFinite(v) && v>=-1))
    throw new RangeError('expected relative thickness changes for existing material labels')
  if (!Number.isFinite(relative) || relative < -1 || (delta_nm!==undefined &&
      !(Array.isArray(delta_nm) && delta_nm.length===layers.length && delta_nm.every(Number.isFinite))))
    throw new RangeError('invalid thickness variation')
  const offsets=delta_nm??layers.map(()=>0)
  const material=layers.map(l=>{
    const id=label(l)
    return typeof id==='string' && Object.hasOwn(material_relative,id) ? 1+material_relative[id] : 1
  })
  const scale=material.map(m=>(1+relative)*m)
  const deposit=(d,i)=>d*(1+relative)*material[i]+offsets[i]
  return {scale,deposit,offsets}
}
