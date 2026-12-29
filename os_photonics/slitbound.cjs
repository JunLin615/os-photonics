"use strict"
// Dual outer certificates for a passive scalar spectrum on a continuous axis.
const ok=(x,m)=>{if(!x)throw new RangeError(m)}
const label=s=>typeof s==="string"&&s.trim()
function profile({source,rows,calibration},knots){
  ok(label(source)&&Array.isArray(rows)&&rows.length>=2&&rows.length<=512,
    "Supply sourced [vacuum nm, relative weight] rows")
  let area=0
  for(let i=0;i<rows.length;i++){
    const r=rows[i]
    ok(Array.isArray(r)&&r.length===2&&r.every(Number.isFinite)&&r[0]>0&&r[1]>=0,
      "Invalid response knot")
    knots.add(r[0])
    if(i){
      const [x,y]=rows[i-1]
      ok(r[0]>x,"Expected increasing wavelengths")
      area+=(r[0]-x)*(r[1]+y)/2
    }
  }
  ok(Number.isFinite(area)&&area>0,"Empty or nonfinite response")
  const {offset_radius_nm:d=0,tv=0,unknown_fraction:h=0}=calibration??{}
  ok(calibration===undefined||(label(calibration?.source)&&
    Object.keys(calibration).every(k=>["offset_radius_nm","tv","unknown_fraction","source"].includes(k))),
    "Specify the origin of line-shape uncertainties")
  ok([d,tv,h].every(v=>Number.isFinite(v)&&v>=0)&&d<rows[0][0]&&tv<=1&&h<=1,
    "Invalid response calibration")
  // Half the L1 translation bound, including both edge jumps.
  const variation=rows[0][1]+rows.at(-1)[1]+rows.slice(1).reduce(
    (s,r,i)=>s+Math.abs(r[1]-rows[i][1]),0)
  const shift=d===0?0:Math.min(1,d*variation/(2*area))
  ok(Number.isFinite(shift),"Unresolved response variation")
  const budget={shift,tv,unknown_fraction:h,padding:Math.min(1,tv+shift)}
  const coefficients=axis=>{
    let j=0
    return axis.slice(1).map((b,i)=>{
      const a=axis[i]
      if(b<=rows[0][0]||a>=rows.at(-1)[0])return [0,0]
      while(rows[j+1][0]<=a)j++
      const [x,y]=rows[j],[u,v]=rows[j+1]
      const value=w=>(y*((u-w)/(u-x))+v*((w-x)/(u-x)))*((b-a)/area)
      return [value(a),value(b)]
    })
  }
  return {coefficients,budget}
}
// On each unit cell return the interval where a linear form is positive.
function positive(a,b){
  if(a<=0&&b<=0)return [0,0]
  if(a>=0&&b>=0)return [0,1]
  return a>0?[0,a/(a-b)]:[a/(a-b),1]
}
const integral=(a,b,l,h)=>(h-l)*(a+(b-a)*(l+h)/2)
module.exports=function slitbound({source,kind,instrument,specimen,polarization,angle_deg,
  readings,target,sweeps=5}){
  ok([source,instrument,specimen].every(label)&&["synthetic","measured","calculated"].includes(kind)&&
    ["s","p","unpolarized"].includes(polarization)&&Number.isFinite(angle_deg)&&Math.abs(angle_deg)<90,
    "Supply one common channel with provenance")
  ok(Array.isArray(readings)&&readings.length>=1&&readings.length<=32&&
    Number.isInteger(sweeps)&&sweeps>0&&sweeps<=20,"Invalid readings or sweep budget")
  const ids=new Set(),knots=new Set(),goal=profile(target,knots)
  const forms=readings.map(({id,T,abs_error_T:e,response,...extra})=>{
    ok(label(id)&&!ids.has(id)&&Number.isFinite(T)&&Number.isFinite(e)&&e>=0&&
      !Object.keys(extra).length,"Invalid reading or mixed conditions")
    ids.add(id)
    return profile(response,knots)
  })
  ok(knots.size*forms.length*sweeps<=100000,"Reduce curve size or sweep count")
  const axis=[...knots].sort((a,b)=>a-b),t=goal.coefficients(axis),k=forms.map(f=>f.coefficients(axis))
  const effective=readings.map(({T,abs_error_T:e},i)=>{
    const {unknown_fraction:h,padding:r}=forms[i].budget
    const lo=T-e,hi=T+e
    // True normalized reading = (1-h) main + h unknown.
    if(lo>1||hi<0)return {T,abs_error_T:e}
    const a=h===1?0:Math.max(0,(lo-h)/(1-h)-r)
    const b=h===1?1:Math.min(1,hi/(1-h)+r)
    return {T:(a+b)/2,abs_error_T:(b-a)/2}
  })
  for(const row of [t,...k])ok(row.every(r=>r.every(Number.isFinite))&&
    Math.abs(row.reduce((s,[a,b])=>s+(a+b)/2,0)-1)<1e-10,"Unresolved normalization")
  function certify(sign){
    const c=readings.map(()=>0)
    function residual(){
      const r=t.map(([a,b])=>[sign*a,sign*b])
      for(let j=0;j<c.length;j++)for(let i=0;i<t.length;i++){
        r[i][0]-=c[j]*k[j][i][0]
        r[i][1]-=c[j]*k[j][i][1]
      }
      return r
    }
    function evaluate(){
      const r=residual()
      let value=0,scale=1
      for(const [a,b] of r)value+=integral(a,b,...positive(a,b))
      effective.forEach(({T,abs_error_T:e},j)=>{
        value+=T*c[j]+e*Math.abs(c[j])
        scale+=Math.abs(c[j])*(1+Math.abs(T)+e)
      })
      ok(Number.isFinite(scale)&&Number.isFinite(value),"Unresolved certificate")
      return {upper:value+1e-10*scale,coefficients:c.slice()}
    }
    let best=evaluate()
    for(let pass=0;pass<sweeps;pass++){
      let changed=false
      for(let j=0;j<c.length;j++){
        const {T,abs_error_T:e}=effective[j],r=residual(),row=k[j]
        // Slopes of the convex objective along coordinate j. The
        // subgradient at coincident zeros contains the selected value.
        function slope(x){
          let total=T+(x>=0?e:-e)
          for(let i=0;i<r.length;i++){
            const [a,b]=row[i],delta=x-c[j]
            total-=integral(a,b,...positive(r[i][0]-delta*a,r[i][1]-delta*b))
          }
          return total
        }
        let l=-1e4,h=1e4
        for(let it=0;it<60;it++){
          const m=(l+h)/2
          if(slope(m)>0)h=m
          else l=m
        }
        const old=c[j]
        c[j]=(l+h)/2
        const next=evaluate()
        if(next.upper<best.upper){best=next;changed=true}
        else c[j]=old
      }
      if(!changed)break
    }
    return best
  }
  const upper=certify(1),negative=certify(-1)
  const {padding:r,unknown_fraction:h}=goal.budget
  const low=Math.max(0,-negative.upper),high=Math.min(1,upper.upper)
  const a=(1-h)*Math.max(0,low-r),b=h+(1-h)*Math.min(1,high+r)
  return {source,kind,instrument,specimen,polarization,angle_deg,ids:[...ids],
    status:low>high?"inconsistent":"outer_only",mean_T:low>high?null:[a,b],
    calibration:{target:goal.budget,readings:forms.map(f=>f.budget),effective},
    upper,negative,segments:t.length}
}
