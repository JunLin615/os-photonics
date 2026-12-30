"use strict"
// Bound ambiguity BEFORE acquiring a reading. Both candidates must
// admit the same future readout under the absolute error limit.
module.exports=function probes(request,options,spectra,range,solve){
  if(!Array.isArray(options)||!options.length||options.length>8||
    request.readings.length>=32)throw Error("Supply one to eight prospective responses")
  const ids=new Set(request.readings.map(r=>r.id))
  const centered=request.readings.map(row=>{
    const l=Math.max(0,row.T-row.abs_error_T),h=Math.min(1,row.T+row.abs_error_T)
    return {...row,T:.5,abs_error_T:(h-l)/2}
  })
  return options.map(({id,response,abs_error_T:e,...extra})=>{
    if(ids.has(id)||response?.calibration!==undefined||Object.keys(extra).length)
      throw Error("Supply unique fixed profiles, hard errors and no future values")
    ids.add(id)
    const test={id,response,T:.5,abs_error_T:e}
    const result=solve({...request,readings:[...centered,test]})
    if(!result.mean_T)throw Error("Unresolved centered pair")
    const upper=Math.min(range[1]-range[0],2*result.mean_T[1]-1,1-2*result.mean_T[0])
    if(!(upper>=0))throw Error("Invalid pair bound")
    const out={id,upper,centered_T:result.mean_T}
    if(!spectra?.low||!spectra?.high)return out
    const rows=response.rows
    let area=0
    for(let i=1;i<rows.length;i++)
      area+=(rows[i][0]-rows[i-1][0])*(rows[i][1]+rows[i-1][1])/2
    function predict(w){
      let value=0
      for(const part of w.parts??[{intervals_nm:w.intervals_nm,weight:1}]){
        for(const [l,h] of part.intervals_nm)for(let i=1;i<rows.length;i++){
          const [a,x]=rows[i-1],[b,y]=rows[i]
          const u=Math.max(a,l),v=Math.min(b,h)
          if(u<v)value+=part.weight*(v-u)*(x+(y-x)*((u-a)+(v-a))/(2*(b-a)))/area
        }
      }
      return w.complement?1-value:value
    }
    const x=predict(spectra.low),y=predict(spectra.high),gap=Math.abs(x-y)
    const weight=gap>2*e?2*e/gap:1
    const separation=weight*Math.abs(spectra.high.target_T-spectra.low.target_T)
    if(!(separation<=upper+1e-8))throw Error("Inconsistent future witness")
    out.pair={predicted_T:[x,y],high_weight:weight,common_T:x+weight*(y-x)/2,
      separation,reading_excess:Math.max(spectra.low.error,spectra.high.error)}
    return out
  })
}
