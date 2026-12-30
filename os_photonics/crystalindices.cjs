'use strict'
const indexAt=require('./materials.cjs').indexAt

// Keep identical ordering for material sources, wavelength evaluations
// and reported indices, including mixtures of crystal descriptions.
module.exports=function crystalindices(solver,layers){
  const basic=solver==='oblique'?['n_o','n_e']:['n_u','n_v']
  const descriptors=layers.map(layer=>{
    if(solver==='oblique'&&layer.oriented_lorentz!==undefined){
      const o=layer.oriented_lorentz
      if(!Array.isArray(o?.terms)||!o.terms.length||o.terms.length>32)
        throw Error('Expected 1 to 32 oriented resonances')
      return {keys:o.terms.map((_,i)=>'susceptibility['+i+']'),
              oriented:true,spec:o.terms.map(()=>o)}
    }
    if(solver==='oblique'&&layer.principal_n!==undefined){
      if(!Array.isArray(layer.principal_n)||layer.principal_n.length!==3)
        throw Error('Expected three principal indices')
      return {keys:[0,1,2].map(i=>'principal_n['+i+']'),array:true,spec:layer.principal_n}
    }
    const keys=solver==='oblique'&&layer.bias_axis!==undefined?
      ['n_plus','n_minus','n_parallel']:basic
    return {keys,spec:keys.map(k=>layer[k])}
  })
  const layer_index_keys=descriptors.map(d=>d.keys)
  const index_keys=layer_index_keys.every(k=>k.join()===layer_index_keys[0].join())?
    (layer_index_keys[0]??basic):null
  return {
    layout:{index_keys,layer_index_keys},
    materials:descriptors.map(d=>d.spec),
    resolve(w){
      return layers.map((l,i)=>{
        const {array,keys,spec}=descriptors[i]
        if(descriptors[i].oriented)return {...l,
          chi:require('./materials.cjs').resonances(l.oriented_lorentz,w).map(t=>t.chi)}
        const n=spec.map(m=>indexAt(m,w))
        return array?{...l,principal_n:n}:{...l,...Object.fromEntries(keys.map((k,j)=>[k,n[j]]))}
      })
    },
    report(values){
      return values.map((l,i)=>descriptors[i].oriented?l.chi:descriptors[i].array?l.principal_n:descriptors[i].keys.map(k=>l[k]))
    }
  }
}
