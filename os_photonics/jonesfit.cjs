"use strict"
const phasefit=require("./phasefit.cjs")
const label=x=>typeof x==="string"&&x.trim()
const pair=x=>Array.isArray(x)&&x.length===2&&x.every(Number.isFinite)
const norm=([x,y])=>x*x+y*y
const add=([a,b],[x,y])=>[a+x,b+y]
const mul=([a,b],[x,y])=>[a*x-b*y,a*y+b*x]
const conj=([x,y])=>[x,-y]
const unit=x=>Array.isArray(x)&&x.length===2&&x.every(pair)&&Math.abs(norm(x[0])+norm(x[1])-1)<1e-10
const ok=(condition,message)=>{if(!condition)throw new RangeError(message)}
const range=values=>[Math.min(...values),Math.max(...values)]

// Largest singular value of a 2x2 power-wave matrix.
function singular([a,b,c,d]){
  const x=norm(a)+norm(c),y=norm(b)+norm(d)
  const off=add(mul(conj(a),b),mul(conj(c),d))
  return Math.sqrt((x+y+Math.hypot(x-y,2*off[0],2*off[1]))/2)
}
module.exports=function jonesfit(input){
  if(input.counting===undefined)return combine(input)
  const {alpha,model,source,qe}=input.counting
  const channels=input.observations.length+(input.other_port?.observations.length??0)
  ok(Number.isInteger(channels)&&channels>0&&Number.isFinite(alpha)&&alpha<1&&
    alpha/channels>=1e-12&&Object.keys(input.counting).every(k=>["alpha","model","source","qe"].includes(k)),
    "Specify one joint counting budget and common detector pair")
  const counting={model,source,qe,alpha:alpha/channels,wavelength_nm:input.wavelength_nm}
  return {...combine({...input,counting}),family_alpha:alpha,channels}
}

function combine(input){
  const first=reconstruct(input)
  const port=input.other_port
  if(port===undefined)return first
  ok(port.same_input_basis===true&&port.orthogonal_output===true&&
    label(port.frame)&&port.frame!==input.frame&&
    Object.keys(port).every(k=>["same_input_basis","orthogonal_output","frame","observations","common_reference"].includes(k)),
    "Specify a distinct orthogonal port with the same incident power basis")
  const second=reconstruct({...input,frame:port.frame,observations:port.observations,
    common_reference:port.common_reference})
  if(!first.center||!second.center)return {first,second,status:"unresolved"}
  // Stack the two maps vertically. Global phase per output port cancels.
  let x=0,y=0,z=[0,0]
  for(const [a,b] of [...first.center,...second.center]){
    x+=norm(a);y+=norm(b)
    z=add(z,mul(conj(a),b))
  }
  const spread=Math.hypot(x-y,2*z[0],2*z[1])
  const peak=(x+y+spread)/2,trough=Math.max(0,(x+y-spread)/2)
  const radius=Math.hypot(first.frobenius_radius,second.frobenius_radius)
  const power=v=>[Math.max(0,Math.sqrt(v)-radius)**2,(Math.sqrt(v)+radius)**2]
  const maximum=power(peak),minimum=power(trough)
  // Stable eigenvector of the nominal 2x2 Hermitian power form.
  const vec=x>=y?[[peak-y,0],conj(z)]:[z,[peak-x,0]]
  const size=Math.hypot(...vec.flat())
  const worst=size>0?vec.map(a=>a.map(v=>v/size)):[[1,0],[0,0]]
  const status=maximum[0]>1+1e-10?"nonpassive":
    [first,second].some(r=>r.status==="holdout_mismatch")?"holdout_mismatch":
    [first,second].some(r=>r.status==="holdout_unresolved")?"holdout_unresolved":
    maximum[1]<=1+1e-10?"passive_cover":"passivity_unresolved"
  return {first,second,status,nominal_basis_power:[x,y],nominal_peak_input:worst,
    nominal_peak:peak,maximum_power:maximum,minimum_power:minimum,frobenius_radius:radius}
}

// For fixed incident coherency C, P(J) = trace(J C J†) is convex.
// P(c+d) = P(c) + DP(c)d + P(d). Minimize the tangent over the box.
function predict(stokes,corners,center,driftRadius){
  ok(Array.isArray(stokes)&&stokes.length===4&&stokes.every(Number.isFinite)&&
     stokes[0]>0&&Math.hypot(...stokes.slice(1))<=stokes[0]*(1+1e-14),"Invalid Stokes probe")
  const [I,Q,U,V]=stokes
  const power=matrix=>{
    let sum=0
    for(const i of [0,2]){
      const a=matrix[i],b=matrix[i+1]
      sum+=norm(a)*(1+Q/I)/2+norm(b)*(1-Q/I)/2+mul(mul(a,conj(b)),[U/I,V/I])[0]
    }
    return Math.max(0,sum)
  }
  const nominal=power(center)
  let lower=nominal,upper=nominal
  for(const m of corners){
    const p=power(m)
    const d=m.map((z,i)=>z.map((v,j)=>v-center[i][j]))
    lower=Math.min(lower,p-power(d))
    upper=Math.max(upper,p)
  }
  const delta=driftRadius*Math.sqrt((1+Math.hypot(Q,U,V)/I)/2)
  const pad=128*Number.EPSILON*(1+upper)
  const bounds_W=[Math.max(0,Math.sqrt(Math.max(0,lower-pad))-delta)**2*I,
    (Math.sqrt(upper+pad)+delta)**2*I]
  ok(bounds_W.every(Number.isFinite),"Unresolved probe scale")
  return {stokes_W:stokes,nominal_W:nominal*I,bounds_W}
}

function reconstruct({source,kind,instrument,specimen,frame,wavelength_nm,
    common_reference,stationary,observations,counting,probe_stokes_W}){
  ok([source,instrument,specimen,frame].every(label)&&["synthetic","measured"].includes(kind)&&
    wavelength_nm>0&&Number.isFinite(wavelength_nm),"Specify common power-wave planes and provenance")
  const meta={source,kind,instrument,specimen,frame,wavelength_nm}
  if(common_reference!==true||stationary!==true)
    return {...meta,status:"unresolved",reason:"common stationary reference required"}
  ok(Array.isArray(observations)&&observations.length>=4&&observations.length<=32,
    "Require four basis measurements and optional independent checks")
  const records=[],basis=Array(4).fill(null),checks=[],ids=new Set()
  for(const row of observations){
    const {id,split,incident,analyzer,scale_W:z,frames}=row
    ok(label(id)&&!ids.has(id)&&pair(z)&&norm(z)>1e-280&&norm(z)<1e280&&
      Object.keys(row).every(k=>['id','split','incident','analyzer','scale_W','frames','calibration'].includes(k))&&
      (split==="fit"||split==="holdout"),"Invalid interferometer channel")
    ids.add(id)
    // z = incident amplitude times conjugate reference amplitude.
    const C=Math.hypot(...z)
    const {magnitude=[1,1],phase_rad=0}=row.calibration??{}
    ok(row.calibration===undefined||label(row.calibration?.source)&&
      Object.keys(row.calibration).every(k=>['source','magnitude','phase_rad'].includes(k)),
      "Supply calibration provenance")
    ok(pair(magnitude)&&magnitude[0]>0&&magnitude[0]<=1&&magnitude[1]>=1&&
       Number.isFinite(phase_rad)&&phase_rad>=0,"Invalid scale uncertainty")
    // |(g exp(iδ)-1) J| ≤ |g exp(iδ)-1| since |J| ≤ 1.
    // Convex in g and maximized at the largest allowed wrapped angle.
    const chord=2*Math.sin(Math.min(Math.PI,phase_rad)/2)
    const drift=Math.max(...magnitude.map(g=>Math.hypot(g-1,Math.sqrt(g)*chord)))
    ok(Number.isFinite(C*magnitude[1])&&Number.isFinite(drift*drift),"Unresolved scale range")
    const measurement=phasefit({source,stationary,counting,frames,cross_limit_W:C*magnitude[1]})
    records.push({id,split,measurement,drift})
    if(!measurement.real_W&&split==='fit')return {...meta,status:'unresolved',reason:measurement.reason,records}
    const data={id,incident,analyzer,z,measurement,drift}
    if(split==="fit"){
      ok([0,1].includes(incident)&&[0,1].includes(analyzer),"Index basis states by 0 or 1")
      const i=2*analyzer+incident
      ok(!basis[i],"Repeated fit channel")
      basis[i]=data
    }else{
      ok(unit(incident)&&unit(analyzer),"Supply unit complex Jones vectors for holdout")
      checks.push(data)
    }
  }
  ok(basis.every(Boolean),"Missing fit channel")
  // Each original rectangular axis remains shared when forming the
  // complex prediction. Rotate only after enumerating the corners.
  function evaluate(mask){
    return basis.map(({measurement:m,z},i)=>{
      const re=m.real_W[(mask>>(2*i))&1],im=m.imag_W[(mask>>(2*i+1))&1]
      return mul([re,im],conj(z).map(x=>x/norm(z)))
    })
  }
  const corners=Array.from({length:256},(_,i)=>evaluate(i))
  const center=corners[0].map((x,i)=>add(x,corners[255][i]).map(t=>t/2))
  const widen=([a,b],d)=>[a-d,b+d]
  const envelope=center.map((_,i)=>[0,1].map(j=>widen(range(corners.map(m=>m[i][j])),basis[i].drift)))
  const driftRadius=Math.hypot(...basis.map(b=>b.drift))
  const upper=Math.max(...corners.map(singular))+driftRadius
  const radius=driftRadius+Math.sqrt(basis.reduce((s,{measurement:m,z})=>s+
    ((m.real_W[1]-m.real_W[0])**2+(m.imag_W[1]-m.imag_W[0])**2)/(4*norm(z)),0))
  const lower=Math.max(0,singular(center)-radius)
  const holdouts=checks.map(({id,incident,analyzer,z,measurement:m,drift})=>{
    const signals=corners.map(matrix=>mul(z,matrix.reduce((sum,c,i)=>
      add(sum,mul(c,mul(conj(analyzer[i>>1]),incident[i%2]))),[0,0])))
    const budget=Math.hypot(...z)*(drift+basis.reduce((s,b,i)=>s+
      b.drift*Math.sqrt(norm(analyzer[i>>1])*norm(incident[i%2])),0))
    const predicted=[0,1].map(j=>widen(range(signals.map(x=>x[j])),budget))
    if(!m.real_W)return {id,predicted_cross_W:predicted,overlap:null,reason:m.reason}
    const gaps=predicted.map(([a,b],i)=>{
      const [l,h]=i?m.imag_W:m.real_W
      return Math.max(0,a-h,l-b)
    })
    return {id,predicted_cross_W:predicted,gap_W:gaps,overlap:gaps.every(v=>v<=1e-10*Math.hypot(...z))}
  })
  const status=lower>1+1e-10?"nonpassive":holdouts.some(h=>h.overlap===false)?"holdout_mismatch":
    holdouts.some(h=>h.overlap===null)?"holdout_unresolved":
    upper<=1+1e-10?"passive_cover":"passivity_unresolved"
  const probe=probe_stokes_W===undefined?undefined:predict(probe_stokes_W,corners,center,driftRadius)
  return {...meta,status,probe,records,holdouts,frobenius_radius:radius,center:[center.slice(0,2),center.slice(2)],
    envelope:[envelope.slice(0,2),envelope.slice(2)],singular_range:[lower,upper]}
}
