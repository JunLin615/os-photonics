"use strict"
// One calibrated reading. Represent T by a convex mixture of two binary
// spectra selected by target density per unit of measured density.
module.exports=function witness(axis,t,k,row,bounds){
  function select(z){
    let reading=0,target=0
    const spans=[]
    for(let i=0;i<t.length;i++){
      const [a,b]=t[i],[c,d]=k[i]
      let u=(1-z)*a-z*c,v=(1-z)*b-z*d
      if(!z||(!c&&!d)){u=1;v=1}
      if(u<=0&&v<=0)continue
      const x=axis[i],width=axis[i+1]-x
      const left=u<0?x+width*(u/(u-v)):x,right=v<0?x+width*(u/(u-v)):axis[i+1]
      if(!(left<right))continue
      const l=(left-x)/width,h=(right-x)/width
      const area=(x,y)=>(h-l)*(x+(y-x)*(l+h)/2)
      reading+=area(c,d)
      target+=area(a,b)
      spans.push([left,right])
    }
    return {reading,target,spans}
  }
  function maximize(mass,complement){
    let l=0,h=1,more=select(0),less=select(1)
    for(let j=0;j<64;j++){
      const z=(l+h)/2
      if(!(l<z&&z<h))break
      const v=select(z)
      if(v.reading>mass){l=z;more=v}
      else {h=z;less=v}
    }
    const diff=more.reading-less.reading
    const w=diff>0?Math.max(0,Math.min(1,(mass-less.reading)/diff)):0
    const mix=key=>{
      const value=w*more[key]+(1-w)*less[key]
      return complement?1-value:value
    }
    const target_T=mix("target"),reading_T=mix("reading")
    const gap=complement?target_T-bounds[0]:bounds[1]-target_T
    const error=Math.max(0,Math.abs(reading_T-row.T)-row.abs_error_T)
    if(!(error<=1e-11&&gap>=-1e-10))throw Error("Unresolved response witness")
    return {target_T,reading_T,error,complement,gap,parts:[
      {weight:w,intervals_nm:more.spans},{weight:1-w,intervals_nm:less.spans}]}
  }
  return {low:maximize(1-Math.max(0,row.T-row.abs_error_T),true),
    high:maximize(Math.min(1,row.T+row.abs_error_T),false)}
}
