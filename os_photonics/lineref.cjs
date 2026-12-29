"use strict"
// Interval propagation for a flat reference R, science S and optional M.
// All net readings are dark-subtracted, calibrated power equivalents.
const nn=x=>Number.isFinite(x)&&x>=0
const pair=a=>Array.isArray(a)&&a.length===2&&a.every(Number.isFinite)
module.exports=function lineref({source,lines_nm:w,only_two_lines,flat_sample,
    reference_floor_mW:floor,R,S,M}){
  const fail=reason=>({source,status:"unresolved",reason})
  if(typeof source!=="string"||!source.trim()||!nn(floor)||!floor)
    throw Error("Supply provenance and a positive reference floor")
  if(!pair(w)||w[0]<=0||w[1]<=0||w[0]===w[1]||only_two_lines!==true)
    return fail("spectral_support")
  if(flat_sample!==true)return fail("sample_response")
  if(!R||!S)return fail("missing_channel")
  for(const ch of M?[R,S,M]:[R,S]){
    if(ch.saturated!==false)return fail("saturation")
    if(!pair(ch.window_s)||ch.window_s[1]<=ch.window_s[0]||
       ch.window_s.some((v,i)=>v!==R.window_s[i]))return fail("timing")
    if(!pair(ch.response)||!ch.response.every(nn)||!Number.isFinite(ch.net_mW)||
       !nn(ch.error_mW))throw Error("Invalid power or response")
    if(!Number.isFinite(ch.net_mW+ch.error_mW))return fail("numeric_range")
    if(ch.net_mW+ch.error_mW<0)return fail("negative_power")
  }
  const range=c=>[Math.max(0,c.net_mW-c.error_mW),c.net_mW+c.error_mW]
  const [r,h]=R.response
  if(!r||r!==h)return fail("nonflat_reference")
  if(range(R)[0]<=floor||M&&range(M)[0]<=floor)return fail("low_reference")
  const A=range(R).map(v=>v/r)
  if(!A.every(Number.isFinite)||A[0]<=0)return fail("numeric_range")
  const divide=([a,b],[l,u])=>[a/u,b/l]
  const ratio=divide(range(S),range(R))
  if(!ratio.every(Number.isFinite))return fail("numeric_range")
  const common={source,A_mW:A,S_over_R:ratio}
  if(!M)return {...common,...fail("single_reference")}
  const [a,b]=M.response
  if(Math.abs(a-b)<=1e-12*Math.max(a,b))return {...common,...fail("proportional")}
  const raw=divide(range(M),A).map(v=>(v-b)/(a-b))
  if(!raw.every(Number.isFinite))return fail("numeric_range")
  const x=[Math.max(0,Math.min(...raw)),Math.min(1,Math.max(...raw))]
  if(x[0]>x[1]+1e-12)return fail("inconsistent_reference")
  if(x[0]>x[1])return fail("boundary_roundoff")
  if(x[0]===0&&x[1]===1)return {...common,...fail("no_color_resolution")}
  const [c,d]=S.response,weights=x.map(f=>c*f+d*(1-f))
  const den=[A[0]*Math.min(...weights),A[1]*Math.max(...weights)]
  if(!(den[0]>0)||!den.every(Number.isFinite))return fail("science_response")
  const q=divide(range(S),den)
  if(!q.every(Number.isFinite))return fail("numeric_range")
  return {...common,status:"bounded",x,q}
}
