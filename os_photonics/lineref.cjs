"use strict"
// Interval propagation for a flat reference R, science S and optional M.
// All net readings are dark-subtracted, calibrated power equivalents.
const nn=x=>Number.isFinite(x)&&x>=0
const pair=a=>Array.isArray(a)&&a.length===2&&a.every(Number.isFinite)
module.exports=function lineref({source,lines_nm:w,only_two_lines,flat_sample,
    reference_floor_mW:floor,R,S,M,witness}){
  const fail=reason=>({source,status:"unresolved",reason})
  if(typeof source!=="string"||!source.trim()||!nn(floor)||!floor)
    throw Error("Supply provenance and a positive reference floor")
  if(!pair(w)||w[0]<=0||w[1]<=0||w[0]===w[1]||only_two_lines!==true)
    return fail("spectral_support")
  if(flat_sample!==true)return fail("sample_response")
  if(!R||!S)return fail("missing_channel")
  const channels=()=>[R,S,...(M?[M]:[]),...(witness?[witness]:[])]
  const calibrated={}
  function convert(ch,key){
    if(ch.counts===undefined)return ch
    if(ch.net_mW!==undefined||ch.error_mW!==undefined)
      throw Error("Provide counts or calibrated power once")
    const {raw_e,dark_e,raw_error_e,dark_error_e,limit_e,gain_e_per_mJ}=ch.counts
    if(![raw_e,dark_e,raw_error_e,dark_error_e,limit_e,gain_e_per_mJ].every(nn)||
       !limit_e||!gain_e_per_mJ)throw Error("Invalid electron calibration")
    const scale=(ch.window_s[1]-ch.window_s[0])*gain_e_per_mJ
    if(!Number.isFinite(scale)||scale<=0)throw Error("Invalid exposure scale")
    const net_mW=(raw_e-dark_e)/scale,error_mW=(raw_error_e+dark_error_e)/scale
    calibrated[key]={net_mW,error_mW}
    return {...ch,net_mW,error_mW}
  }
  for(const ch of channels()){
    if(ch.saturated!==false)return fail("saturation")
    if(!pair(ch.window_s)||ch.window_s[1]<=ch.window_s[0]||
       ch.window_s.some((v,i)=>v!==R.window_s[i]))return fail("timing")
  }
  R=convert(R,"R")
  S=convert(S,"S")
  if(M)M=convert(M,"M")
  if(witness)witness=convert(witness,"witness")
  for(const ch of channels()){
    if(ch.counts){
      const {raw_e,dark_e,raw_error_e,dark_error_e,limit_e}=ch.counts
      if(Math.max(raw_e+raw_error_e,dark_e+dark_error_e)>=limit_e)return fail("saturation")
    }
    if(!pair(ch.response)||!ch.response.every(nn)||!Number.isFinite(ch.net_mW)||
       !nn(ch.error_mW))throw Error("Invalid power or response")
    if(!Number.isFinite(ch.net_mW+ch.error_mW))return fail("numeric_range")
    if(ch.net_mW+ch.error_mW<0)return fail("negative_power")
  }
  const errors=c=>c.response_error===undefined?[0,0]:c.response_error
  for(const ch of channels()){
    const e=errors(ch)
    if(!pair(e)||!e.every((v,i)=>nn(v)&&v<=ch.response[i]&&Number.isFinite(v+ch.response[i])))
      throw Error("Invalid response uncertainty")
  }
  const range=c=>[Math.max(0,c.net_mW-c.error_mW),c.net_mW+c.error_mW]
  const [r,h]=R.response
  if(!r||r!==h)return fail("nonflat_reference")
  if(range(R)[0]<=floor||M&&range(M)[0]<=floor)return fail("low_reference")
  // A flat nominal reference may actually have wavelength-dependent gain.
  const er=Math.max(...errors(R))
  if(er>=r)return fail("reference_calibration")
  const A=range(R).map((v,i)=>v/(i?r-er:r+er))
  if(!A.every(Number.isFinite)||A[0]<=0)return fail("numeric_range")
  const divide=([a,b],[l,u])=>[a/u,b/l]
  const ratio=divide(range(S),range(R))
  if(!ratio.every(Number.isFinite))return fail("numeric_range")
  const common={source,...(Object.keys(calibrated).length?{calibrated}:{}),A_mW:A,S_over_R:ratio}
  if(!M)return {...common,...fail("single_reference")}
  const [a,b]=M.response
  if(Math.abs(a-b)<=1e-12*Math.max(a,b))return {...common,...fail("proportional")}
  // Projection of the coefficient box. For x in [0,1], the weighted
  // response can shift by no more than the larger line uncertainty.
  const [ea,eb]=errors(M),em=Math.max(ea,eb)
  if(Math.abs(a-b)<=ea+eb)return {...common,...fail("calibration_overlap")}
  const raw=divide(range(M),A).map((v,i)=>(v+(i?em:-em)-b)/(a-b))
  if(!raw.every(Number.isFinite))return fail("numeric_range")
  const x=[Math.max(0,Math.min(...raw)),Math.min(1,Math.max(...raw))]
  if(x[0]>x[1]+1e-12)return fail("inconsistent_reference")
  if(x[0]>x[1])return fail("boundary_roundoff")
  if(x[0]===0&&x[1]===1)return {...common,...fail("no_color_resolution")}
  const [c,d]=S.response,[ec,ed]=errors(S)
  const weights=x.flatMap(f=>[-1,1].map(s=>(c+s*ec)*f+(d+s*ed)*(1-f)))
  const den=[A[0]*Math.min(...weights),A[1]*Math.max(...weights)]
  if(!(den[0]>0)||!den.every(Number.isFinite))return fail("science_response")
  const q=divide(range(S),den)
  if(!q.every(Number.isFinite))return fail("numeric_range")
  // Clip the nonnegative line-power triangle by both measurement strips.
  // Use an enclosing triangle twice as large for endpoint roundoff.
  if(!Number.isFinite(2*A[1]))return fail("numeric_range")
  let vertices=[[0,0],[2*A[1],0],[0,2*A[1]]]
  for(const channel of [R,M]){
    const [u,v]=channel.response,[eu,ev]=errors(channel)
    for(const sign of [1,-1]){
      const bound=range(channel)[sign===1?1:0]
      // The minimum possible response cannot exceed the upper reading.
      // The maximum possible response must reach the lower reading.
      const dist=([a,b])=>sign*((u-sign*eu)*a+(v-sign*ev)*b-bound)
      const next=[]
      for(let i=0;i<vertices.length;i++){
        const from=vertices[i],to=vertices[(i+1)%vertices.length]
        const l=dist(from),r=dist(to)
        if(!Number.isFinite(l-r))return fail("numeric_range")
        if(l<=0)next.push(from)
        if((l<0&&r>0)||(l>0&&r<0)){
          const f=l/(l-r)
          next.push(from.map((z,j)=>(1-f)*z+f*to[j]))
        }
      }
      vertices=next
    }
  }
  if(!vertices.length)return fail("empty_or_degenerate_region")
  const fractions=vertices.map(([a,b])=>a/(a+b))
  const signals=vertices.flatMap(([a,b])=>[-1,1].map(k=>(c+k*ec)*a+(d+k*ed)*b))
  const jointQ=divide(range(S),[Math.min(...signals),Math.max(...signals)])
  if(![...fractions,...signals,...jointQ].every(Number.isFinite))return fail("numeric_range")
  const joint={vertices_mW:vertices,x:[Math.min(...fractions),Math.max(...fractions)],q:jointQ}
  if(witness){
    // Predict a held-out source monitor without using it in the fit.
    const [l,h]=witness.response,[el,eh]=errors(witness)
    const predicted=vertices.flatMap(([a,b])=>[-1,1].map(k=>(l+k*el)*a+(h+k*eh)*b))
    if(!predicted.every(Number.isFinite))return fail("numeric_range")
    const predicted_mW=[Math.min(...predicted),Math.max(...predicted)]
    const observed_mW=range(witness)
    const gap_mW=Math.max(0,observed_mW[0]-predicted_mW[1],predicted_mW[0]-observed_mW[1])
    common.witness={predicted_mW,observed_mW,gap_mW}
    if(gap_mW>0)return {...common,...fail("witness_mismatch")}
  }
  return {...common,status:"bounded",x,q,joint}
}
