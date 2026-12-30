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
  readings,target,sweeps=5,scale_cover,witness=false,probes}){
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
  // A signed combination can isolate a weak passband even when no
  // coordinate alone improves the certificate. Fit the two endpoints
  // in each cell, then validate on the continuum with the same integral.
  function seed(){
    function dot(a,b){
      let z=0
      for(let i=0;i<a.length;i++)z+=a[i][0]*b[i][0]+a[i][1]*b[i][1]
      return z
    }
    const n=k.length
    const gram=k.map(row=>[...k.map(s=>dot(row,s)),dot(row,t)])
    for(let i=0;i<n;i++){
      gram[i][i]+=1e-13
    }
    for(let i=0;i<n;i++){
      let pivot=i
      for(let j=i+1;j<n;j++)if(Math.abs(gram[j][i])>Math.abs(gram[pivot][i]))pivot=j
      if(Math.abs(gram[pivot][i])<1e-15)return Array(n).fill(0)
      const swap=gram[pivot];gram[pivot]=gram[i];gram[i]=swap
      const d=gram[i][i]
      for(let j=i;j<=n;j++)gram[i][j]/=d
      for(let j=0;j<n;j++)if(j!==i){
        const f=gram[j][i]
        for(let l=i;l<=n;l++)gram[j][l]-=f*gram[i][l]
      }
    }
    return gram.map(r=>Number.isFinite(r[n])?Math.min(1e4,Math.max(-1e4,r[n])):0)
  }
  const trial=seed()
  function certify(sign,useSeed){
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
    for(let i=0;i<c.length;i++)c[i]=sign*trial[i]
    const seeded=evaluate()
    if(useSeed&&seeded.upper<best.upper)best=seeded
    else c.fill(0)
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
  function choose(sign){
    const plain=certify(sign,false)
    if(readings.length===1)return plain
    const joint=certify(sign,true)
    return plain.upper<joint.upper?plain:joint
  }
  const upper=choose(1),negative=choose(-1)
  const {padding:r,unknown_fraction:h}=goal.budget
  const low=Math.max(0,-negative.upper),high=Math.min(1,upper.upper)
  const a=(1-h)*Math.max(0,low-r),b=h+(1-h)*Math.min(1,high+r)
  ok(typeof witness==="boolean"&&(!witness||(
    scale_cover===undefined&&[goal,...forms].every(f=>!f.budget.padding&&!f.budget.unknown_fraction))),
    "Spectrum witness needs fixed calibrated readings and target without a coating prior")
  const spectra=witness&&low<=high?(readings.length===1?
    require("./slitwitness.cjs")(axis,t,k[0],readings[0],[a,b]):
    require("./slitmoments.cjs")(axis,t,k,readings,[a,b])):undefined
  if(probes!==undefined)ok(scale_cover===undefined&&[goal,...forms].every(
    f=>!f.budget.padding&&!f.budget.unknown_fraction),"Use fixed profiles for prospective ambiguity")
  const prospective=probes!==undefined&&low<=high?require("./slitprobes.cjs")(
    {source,kind,instrument,specimen,polarization,angle_deg,readings,target,sweeps},
    probes,spectra,[a,b],slitbound):undefined
  const cover=scale_cover===undefined?undefined:
    infer(scale_cover,readings,effective,angle_deg,polarization)
  return {cover,spectra,prospective,source,kind,instrument,specimen,polarization,angle_deg,ids:[...ids],
    status:low>high?"inconsistent":"outer_only",mean_T:low>high?null:[a,b],
    calibration:{target:goal.budget,readings:forms.map(f=>f.budget),effective},
    upper,negative,segments:t.length}
}

// Exact ratio reduction for a lossless nondispersive coating on a
// semi-infinite substrate. Response weights live on indicated wavelength.
function infer(request,readings,effective,angle_deg,polarization){
  const {stack,source,thickness_scale:d,wavelength_scale:w,
    cells=32,max_intervals=16,probe}=request
  const n=request.wavelength_cells
  const positive=x=>Number.isFinite(x)&&x>0
  const interval=x=>Array.isArray(x)&&x.length===2&&x.every(positive)&&x[1]>=x[0]
  ok(label(source)&&interval(d)&&interval(w)&&["s","p"].includes(polarization)&&
     Object.keys(request).every(k=>["stack","source","thickness_scale","wavelength_scale","cells","wavelength_cells","max_intervals","probe"].includes(k)),
     "Require sourced scales and a single polarization")
  ok(Object.keys(stack).every(k=>["incident_n","substrate_n","layers"].includes(k))&&
    positive(stack.incident_n??1)&&positive(stack.substrate_n)&&
    Array.isArray(stack.layers)&&stack.layers.length&&stack.layers.every(l=>
      Object.keys(l).every(k=>["n","thickness_nm"].includes(k))&&(n!==undefined||positive(l.n))&&positive(l.thickness_nm)),
    "Require positive layer thicknesses, real half spaces and a front stack. Dispersive layers need wavelength_cells")
  ok(Number.isInteger(cells)&&cells>=1&&cells<=512&&Number.isInteger(max_intervals)&&
    max_intervals>0&&(n===undefined||Number.isInteger(n)&&n>0&&n<=512)&&cells*(n??1)*(readings.length+(probe?1:0))*(stack.layers.length+1)*max_intervals<=300000,
    "Reduce ratio cover budget")
  const bound=require("./bandbound.cjs")
  if(probe!==undefined){
    ok(probe&&["indicated","absolute"].includes(probe.axis)&&
      Object.keys(probe).every(k=>["source","rows","axis","calibration"].includes(k)),
      "Declare probe wavelength axis")
    profile(probe,new Set())
  }
  if(n!==undefined)return boxes(request,readings,effective,angle_deg,polarization)
  const l=d[0]/w[1],h=d[1]/w[0]
  ok(positive(l)&&positive(h),"Invalid scale ratio")
  const axis=Array.from({length:cells+1},(_,i)=>i===cells?h:l+(h-l)*(i/cells))
  const retained=[],excluded=[]
  for(let i=0;i<cells;i++){
    const ratio=axis.slice(i,i+2)
    let reject=false
    for(const [j,{id,response:{source,rows}}] of readings.entries()){
      const {T,abs_error_T:e}=effective[j]
      const {mean_T:[a,b]}=bound({stack,angle_deg,polarization,
        method:"affine",scale_range:ratio,response_weight:{source,rows},
        range_nm:[rows[0][0],rows.at(-1)[0]],tolerance:1e-6,max_intervals})
      const gap=Math.max(a-T-e,T-e-b)
      if(gap>1e-9){
        excluded.push({ratio,id,mean_T:[a,b],gap})
        reject=true
        break
      }
    }
    if(!reject){
      const last=retained.at(-1)
      if(last&&last[1]===ratio[0])last[1]=ratio[1]
      else retained.push(ratio)
    }
  }
  const regions=retained.map(([a,b])=>({ratio:[a,b],
    thickness_scale:[Math.max(d[0],a*w[0]-1e-12*d[1]),Math.min(d[1],b*w[1]+1e-12*d[1])],
    wavelength_scale:[Math.max(w[0],d[0]/b-1e-12*w[1]),Math.min(w[1],d[1]/a+1e-12*w[1])]}))
  if(probe){
    const {source,rows,axis}=probe
    const {padding:p,unknown_fraction:f}=profile(probe,new Set()).budget
    for(const region of regions){
      const scale_range=axis==="indicated"?region.ratio:region.thickness_scale
      const {mean_T:[a,b]}=bound({stack,angle_deg,polarization,scale_range,
        method:"affine",response_weight:{source,rows},
        range_nm:[rows[0][0],rows.at(-1)[0]],tolerance:1e-6,max_intervals})
      region.probe_T=[(1-f)*Math.max(0,a-p),f+(1-f)*Math.min(1,b+p)]
    }
  }
  return {source,status:regions.length?"outer_only":"excluded",regions,excluded,cells}
}

// D and W are independent. Keep the optical tables on the true axis.
// A varying W dilates the normalized response in wavelength, or
// translates it in log wavelength. Bound that change in total variation.
function boxes(request,readings,effective,angle_deg,polarization){
  const {stack,source,thickness_scale:d,wavelength_scale:w,
    cells=32,wavelength_cells:n,max_intervals=16,probe}=request
  const bound=require("./bandbound.cjs")
  const split=([a,b],m)=>Array.from({length:m+1},(_,i)=>i===m?b:a+(b-a)*(i/m))
  const D=split(d,cells),W=split(w,n)
  function predict({rows,source},scale_range,[l,h]){
    const mid=(l+h)/2
    const physical=rows.map(([x,y])=>[x*mid,y])
    let tv=0
    if(l<h){
      const [a,p]=rows[0],[b,q]=rows.at(-1)
      ok(p===0&&q===0,"Use zero-ended profiles for a varying wavelength scale")
      ok(a*l<physical[0][0]&&b*h>physical.at(-1)[0],"Unresolved wavelength cell")
      physical.unshift([a*l,0])
      physical.push([b*h,0])
      let area=0,variation=0
      for(let i=1;i<rows.length;i++){
        const [x,y]=rows[i-1],[u,v]=rows[i]
        area+=(u-x)*(y+v)/2
        // Integral of |g+t g'| <= area + integral of t |g'|.
        variation+=(x+u)*Math.abs(v-y)/2
      }
      tv=Math.min(1,Math.max(Math.log(mid/l),Math.log(h/mid))*(1+variation/area)/2)
    }
    const {mean_T:[a,b],intervals}=bound({stack,angle_deg,polarization,
      method:"taylor",scale_range,response_weight:{source,rows:physical},
      range_nm:[physical[0][0],physical.at(-1)[0]],tolerance:1e-6,max_intervals})
    let low=1,high=0
    for(const row of intervals){
      low=Math.min(low,row.min)
      high=Math.max(high,row.max)
    }
    ok(Number.isFinite(tv),"Unresolved dilation bound")
    const pad=tv*(high-low)+1e-10
    return [Math.max(low,a-pad),Math.min(high,b+pad)]
  }
  const regions=[],excluded=[]
  for(let i=0;i<cells;i++)for(let k=0;k<n;k++){
    const thickness_scale=D.slice(i,i+2),wavelength_scale=W.slice(k,k+2)
    const region={thickness_scale,wavelength_scale}
    let reject=false
    for(const [j,{id,response}] of readings.entries()){
      const [a,b]=predict(response,thickness_scale,wavelength_scale)
      const {T,abs_error_T:e}=effective[j],gap=Math.max(a-T-e,T-e-b)
      if(gap>1e-9){
        excluded.push({...region,id,mean_T:[a,b],gap})
        reject=true
        break
      }
    }
    if(reject)continue
    if(probe){
      const {padding:p,unknown_fraction:f}=profile(probe,new Set()).budget
      const [a,b]=predict(probe,thickness_scale,probe.axis==="absolute"?[1,1]:wavelength_scale)
      region.probe_T=[(1-f)*Math.max(0,a-p),f+(1-f)*Math.min(1,b+p)]
    }
    regions.push(region)
  }
  return {source,status:regions.length?"outer_only":"excluded",regions,excluded,cells,wavelength_cells:n}
}

module.exports.profile=profile
