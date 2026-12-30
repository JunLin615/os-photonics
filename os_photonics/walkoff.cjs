"use strict"
const plate=require("./backside.cjs")
const film=require("./film.cjs")
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c]
const dot=([a,b],[c,d])=>a*c+b*d
const mag=a=>Math.hypot(...a)

// Normal probability over an interval, without subtraction in the wings.
// Integrate directly over panels no longer than one standard deviation.
const roots=[.1834346424956498,.525532409916329,.7966664774136267,.9602898564975363]
const weights=[.362683783378362,.3137066458778873,.2223810344533745,.1012285362903763]
function probability(a,b){
  a=Math.max(-10,a);b=Math.min(10,b)
  if(!(b>a))return 0
  const count=Math.ceil(b-a),h=(b-a)/(2*count)
  let sum=0
  for(let j=0;j<count;j++){
    const x=a+(2*j+1)*h
    for(let i=0;i<4;i++){
      const d=h*roots[i]
      sum+=weights[i]*(Math.exp(-.5*(x-d)**2)+Math.exp(-.5*(x+d)**2))
    }
  }
  return h*sum/Math.sqrt(2*Math.PI)
}
module.exports=function walkoff({source,stack,waist_nm:w,reflection_x_nm:xr=0,
  transmission_x_nm:xt,slit_nm,slit_pair,slit_coherence:scan,slit_layer_steps:steps,slit_sensitivity=false,slit_shift_nm:shiftRange,thickness_radius_nm:radius,angular_samples,returns:n=24,atol=1e-8}){
  if(typeof source!=="string"||!source.trim()||!(Number.isFinite(w)&&w>0)||
    !Number.isInteger(n)||n<1||n>512||!(Number.isFinite(atol)&&atol>0))
    throw Error("Invalid Gaussian footprint or return budget")
  if(slit_nm!==undefined&&(!Array.isArray(slit_nm)||slit_nm.length!==2||
      !slit_nm.every(Number.isFinite)||!(slit_nm[0]<slit_nm[1])))throw Error("Expected increasing slit limits")
  if(shiftRange!==undefined&&(!slit_nm||angular_samples===undefined||!Array.isArray(shiftRange)||
    shiftRange.length!==2||!shiftRange.every(Number.isFinite)||shiftRange[0]>shiftRange[1]||
    !Number.isFinite(shiftRange[1]-shiftRange[0])))throw Error("Specify angular slit shift range")
  if(typeof slit_sensitivity!=="boolean"||slit_sensitivity&&(!slit_nm||angular_samples===undefined))
    throw Error("Slit sensitivity requires angular samples and a finite interval")
  if(scan!==undefined){
    const interval=x=>Array.isArray(x)&&x.length===2&&x.every(Number.isFinite)&&x[0]<=x[1]
    if(!slit_nm||!angular_samples||!interval(scan?.range)||scan.range[0]<0||scan.range[1]>1||
      !(scan.range[0]<=stack.coherence&&stack.coherence<=scan.range[1])||
      typeof scan.source!=="string"||!scan.source.trim()||
      (scan.observed_T!==undefined&&!interval(scan.observed_T)))
      throw Error("Expected sourced coherence interval including nominal, angular slit and optional observed T range")
  }
  if(steps!==undefined){
    if(!Array.isArray(steps)||!steps.length||steps.length>256||
      !slit_nm||angular_samples===undefined||4*angular_samples**2*steps.length>8000000||
      slit_pair!==undefined||shiftRange!==undefined||radius!==undefined)
      throw Error("Layer steps need a nominal single-beam slit and bounded angular work")
    if(steps.filter(item=>item?.partner!==undefined).length*angular_samples*
       ((stack.layers?.length??0)+(stack.back_layers?.length??0)+1)>100000)
      throw Error("Too many paired film steps")
    for(const item of steps){
      const i=item?.layer,delta=item?.delta_nm
      if(!Number.isInteger(i)||i<0||i>=(stack.layers?.length??0)||
        !Number.isFinite(delta)||stack.layers[i].thickness_nm+delta<0)
        throw Error("Expected a front layer and feasible thickness change")
      if(item.partner!==undefined){
        const j=item.partner?.layer,h=item.partner?.delta_nm
        if(!Number.isInteger(j)||j===i||j<0||j>=stack.layers.length||
           !Number.isFinite(h)||stack.layers[j].thickness_nm+h<0)
          throw Error("Expected a distinct partner layer and feasible thickness change")
      }
    }
    slit_sensitivity=true
  }
  if(slit_pair!==undefined){
    if(!slit_nm||!angular_samples||angular_samples>256||shiftRange||slit_sensitivity||radius!==undefined)
      throw Error("Paired slit requires nominal coherent angular grid, at most 256 samples")
    require("./slitpair.cjs").validate(slit_pair)
  }
  const plane=plate(stack),{coefficient,g,coherence:mu}=plate.reflection(stack)
  const front=film(stack)
  const theta=plane.substrate_angle_deg*Math.PI/180
  const step=2*stack.substrate_thickness_nm*Math.tan(theta)
  if(xt===undefined)xt=step/2
  if(![xr,xt,step].every(Number.isFinite)||!(mag(g)<1))throw Error("Invalid walkoff or feedback")
  const back=film({incident_n:front.indices.at(-1)[0],substrate_n:stack.exit_n??1,
    layers:stack.back_layers??[],angle_deg:plane.substrate_angle_deg,
    wavelength_nm:stack.wavelength_nm,polarization:stack.polarization})
  const t0=Math.sqrt(front.T*back.T*plane.single_pass_power)
  const overlap=x=>Math.exp(-.5*(x/w)**2)
  function sum(amps,origin,center){
    const projection=amps.map((_,i)=>overlap(origin+i*step-center))
    // Product of shifted envelopes has the same intensity width,
    // centered at the midpoint of the two path axes.
    const fraction=slit_nm&&Array.from({length:2*amps.length-1},(_,k)=>{
      const x=origin+k/2*step
      if(!Number.isFinite(x))throw Error("Unresolved path position")
      return probability((slit_nm[0]-x)/w*2,(slit_nm[1]-x)/w*2)
    })
    let total=0,coupled=0,norm=0,passed=0
    for(let i=0;i<amps.length;i++){
      norm+=mag(amps[i])
      for(let j=0;j<=i;j++){
        const power=(i===j?1:2*mu**(i-j))*dot(amps[i],amps[j])
        const pair=power*overlap((i-j)*step)
        total+=pair
        if(fraction)passed+=pair*fraction[i+j]
        coupled+=power*projection[i]*projection[j]
      }
    }
    const tail=mag(amps.at(-1))*mag(g)/(1-mag(g))
    const truncation=tail*(2*norm+tail)
    if(![total,coupled,truncation].every(Number.isFinite))throw Error("Unresolved path sum")
    const slit=fraction?{slit_nm,passed,outside:total-passed}:undefined
    return {total,coupled,center_nm:center,truncation,...(slit?{slit}:{})}
  }
  function enclose(amps,offset,center,error){
    const d=stack.substrate_thickness_nm
    if(!(Number.isFinite(radius)&&radius>=0&&radius<d)||stack.alpha_power_m_inv)
      throw Error("Thickness band requires a lossless substrate and radius smaller than thickness")
    const shift=Math.abs(step)*radius/d
    const phase=4*Math.PI*front.indices.at(-1)[0]*Math.cos(theta)*radius/stack.wavelength_nm
    if(!Number.isFinite(shift+phase))throw Error("Thickness band overflow")
    const weight=(x,r)=>[overlap(Math.abs(x)+r),overlap(Math.max(0,Math.abs(x)-r))]
    const proj=amps.map((_,i)=>weight((i+offset)*step-center,(i+offset)*shift))
    const total=[-error,error],coupled=[-error,error],passed=[-error,error]
    const probabilities=slit_nm&&Array.from({length:2*amps.length-1},(_,k)=>{
      const x=(offset+k/2)*step,r=(offset+k/2)*shift
      const [lo,hi]=slit_nm
      const center=lo/2+hi/2
      const fraction=t=>probability((lo-t)/w*2,(hi-t)/w*2)
      const nearest=Math.min(x+r,Math.max(center,x-r))
      return [Math.min(fraction(x-r),fraction(x+r)),fraction(nearest)]
    })
    function accumulate(bounds,lo,hi,a,b){
      bounds[0]+=lo*(lo>=0?a:b)
      bounds[1]+=hi*(hi>=0?b:a)
    }
    for(let i=0;i<amps.length;i++)for(let j=0;j<=i;j++){
      const k=i-j,scale=(k?2*mu**k:1)*mag(amps[i])*mag(amps[j])
      if(!scale)continue
      // Distance to a constructive phase in [0,pi]. Coherence multiplies
      // the harmonic, while a physical thickness shift rotates its phase.
      const [a,b]=amps[i],[c,e]=amps[j]
      const angle=Math.abs(Math.atan2(b*c-a*e,a*c+b*e))
      const lo=scale*Math.cos(Math.min(Math.PI,angle+k*phase))
      const hi=scale*Math.cos(Math.max(0,angle-k*phase))
      const [a0,a1]=weight(k*step,k*shift)
      accumulate(total,lo,hi,a0,a1)
      if(probabilities){
        const [b0,b1]=probabilities[i+j]
        accumulate(passed,lo,hi,a0*b0,a1*b1)
      }
      accumulate(coupled,lo,hi,proj[i][0]*proj[j][0],proj[i][1]*proj[j][1])
    }
    return {total,coupled,...(probabilities?{passed}:{})}
  }
  const R=[front.r,coefficient],T=[[t0,0]]
  for(let i=1;i<=n;i++){
    T.push(mul(T.at(-1),g))
    if(i<n)R.push(mul(R.at(-1),g))
  }
  const reflection=sum(R,0,xr),transmission=sum(T,step/2,xt)
  if(radius!==undefined){
    reflection.bounds=enclose(R,0,xr,reflection.truncation)
    transmission.bounds=enclose(T,.5,xt,transmission.truncation)
  }
  const residual=1-reflection.total-transmission.total
  const angular=angular_samples===undefined?undefined:spectrum(stack,w,xr,xt,angular_samples,atol,radius,n,slit_nm,shiftRange,slit_sensitivity,slit_pair,steps,scan)
  if(angular)angular.minus_rigid={R:angular.R-reflection.total,T:angular.T-transmission.total,
    ...(slit_nm?{slit_R:angular.slit_R-reflection.slit.passed,
      slit_T:angular.slit_T-transmission.slit.passed}:{}),
    matched_R:angular.matched_R-reflection.coupled,matched_T:angular.matched_T-transmission.coupled}
  return {source,plane,step_nm:step,reflection,transmission,residual,angular,
    status:angular?.status!=="unresolved"&&Math.max(reflection.truncation,transmission.truncation)<=atol?"sampled":"unresolved"}
}

// Coherent 1D flux-normalized spectrum. Resolve both faces in one film.
function spectrum(stack,w,xr,xt,samples,atol,radius,returns,slit,shiftRange,sensitivity,pair,steps,scan){
  const {wavelength_nm:lambda,angle_deg=0,polarization,incident_n=1,exit_n=1,
    layers=[],back_layers=[],substrate_n,substrate_thickness_nm:d}=stack
  const index=require("./materials.cjs").indexAt
  // A single vacuum wavelength is shared by every direction and
  // perturbation. Keep resolved indices local to this invocation.
  const resolved=rows=>rows.map(layer=>({...layer,n:index(layer.n,lambda)}))
  stack={...stack,layers:resolved(layers),back_layers:resolved(back_layers),
    incident_n:index(incident_n,lambda),exit_n:index(exit_n,lambda),
    substrate_n:index(substrate_n,lambda)}
  const ni=stack.incident_n[0],ns=stack.substrate_n[0]
  const [ne,k]=stack.exit_n
  const partial=stack.coherence!==1||scan!==undefined
  if(partial&&(sensitivity||pair||shiftRange||radius!==undefined||samples>256))
    throw Error('Partial coherence requires fixed geometry and at most 256 angular samples')
  if((stack.alpha_power_m_inv??0)!==0||k!==0||
     !Number.isInteger(samples)||samples<16||samples>2048||
     (layers.length+back_layers.length+1)*samples>100000)
    throw Error("Angular check needs lossless surroundings and a bounded grid")
  const k0=2*Math.PI/lambda,s0=ni*Math.sin(angle_deg*Math.PI/180)
  const edge=Math.abs(s0)+8/(k0*w)
  if(edge>=Math.min(ni,ne,ns))throw Error("Angular support crosses cutoff")
  if(slit&&(samples>512||!Number.isFinite((slit[1]-slit[0])/w)))
    throw Error("Use at most 512 angular samples with resolved slit")
  const all=[...stack.layers,{n:stack.substrate_n,thickness_nm:d},...stack.back_layers]
  // Integrate Re(E H*) on a finite interval. Off-diagonal terms
  // use the symmetric admittance factor for power-normalized waves.
  const plans=new Map()
  function flux(rows,norm,slopes){
    const n=rows.length,width=slit[1]-slit[0],center=slit[0]/2+slit[1]/2
    const dk=16/n/w
    const adj=slopes?rows.map(()=>[0,0]):null
    let sum=0,curvature=0
    const samples=shiftRange?Array(129).fill(0):null
    const step=shiftRange?(shiftRange[1]-shiftRange[0])/128:0
    const fast=!adj&&n>=128
    if(fast&&!plans.has(n))plans.set(n,require('./slitlags.cjs')(n))
    const lag=fast?plans.get(n)(rows):null
    for(let d=0;d<n;d++){
      const phase=d*dk*center,z=d*dk*width/2
      const scale=(z?Math.sin(z)/z:1)/norm*dk*width/(2*Math.PI)
      const co=scale*Math.cos(phase),si=scale*Math.sin(phase)
      let x=0,y=0
      if(lag){x=lag[0][d];y=lag[1][d]}
      else for(let i=d;i<n;i++){
        const [a,b,p]=rows[i],[c,e,q]=rows[i-d]
        const factor=d?p/q+q/p:1
        const re=factor*(a*c+b*e),im=factor*(b*c-a*e)
        x+=re;y+=im
        if(adj){
          const u=re*co-im*si,v=im*co+re*si
          adj[i][0]+=u;adj[i][1]+=v
          adj[i-d][0]+=u;adj[i-d][1]-=v
        }
      }
      sum+=scale*(x*Math.cos(phase)-y*Math.sin(phase))
      if(samples){
        curvature+=Math.abs(scale)*Math.hypot(x,y)*(d*dk*step)**2/8
        for(let j=0;j<=128;j++){
          const t=phase+d*dk*(shiftRange[0]+step*j)
          samples[j]+=scale*(x*Math.cos(t)-y*Math.sin(t))
        }
      }
    }
    const band=samples?[Math.min(...samples)-curvature,Math.max(...samples)+curvature]:null
    const gradient=adj&&all.map((_,j)=>adj.reduce((s,[a,b],i)=>{
      const [u,v]=slopes[i][j]
      return s+a*u-b*v
    },0))
    return {sum,band,samples,curvature,gradient}
  }
  // At fixed transverse wavenumber, 1/t is a linear combination
  // of exp(±i beta d) for any ONE variable layer.
  function rescale(row,beta,slope,delta){
    if(!(Math.hypot(row[0],row[1])>1e-280))throw Error("Underflow in layer step")
    const x=beta[0]*delta,y=beta[1]*delta
    if(Math.hypot(x,y)>40) throw Error("Layer phase change too large")
    const den=dot(beta,beta)
    const q=mul([Math.sin(x)*Math.cosh(y),Math.cos(x)*Math.sinh(y)],
      [beta[0]/den,-beta[1]/den])
    const [a,b]=mul(q,slope)
    const u=Math.cos(x)*Math.cosh(y)-a,v=-Math.sin(x)*Math.sinh(y)-b
    const scale=u*u+v*v
    if(!(Math.sqrt(scale)>1e-9*(1+Math.cosh(y)+Math.hypot(a,b))))
      throw Error("Unresolved thickness update")
    return [(row[0]*u+row[1]*v)/scale,(row[1]*u-row[0]*v)/scale,row[2],row[3]]
  }
  // Interpolate the slit POWER between zero and one finite step.
  // Bound both field derivatives along that same thickness path.
  function accumulate(bounds,row,beta,slope,h){
    if(!bounds.ok)return
    const b=mag(beta),g=mag(slope),x=b*Math.abs(h)
    const lower=1-2*Math.sinh(x/2)**2-g*Math.abs(h)*(x?Math.sinh(x)/x:1)
    if(!(lower>1e-8)){bounds.ok=false;return}
    const rate=(b*Math.sinh(x)+g*Math.cosh(x))/lower
    const field=Math.hypot(row[0],row[1])/lower
    const values=[field,field*rate,field*(b*b+2*rate*rate)]
    values.forEach((v,i)=>{
      bounds.E[i]+=v/row[2]
      bounds.H[i]+=v*row[2]
    })
  }
  // Move a second front layer along the SAME dimensionless fraction f.
  // 1/t is bilinear in each layer's cos(beta*h*f), sin(beta*h*f)/beta.
  // Use a second stack at the first endpoint to recover the cross term.
  function paired(bounds,row,r,step,after){
    const i=step.layer,j=step.partner.layer,h=step.delta_nm,k=step.partner.delta_nm
    const wave=l=>r.fields[l].q.map(v=>v*k0)
    const beta=wave(i),gamma=wave(j)
    const x=mag(beta)*Math.abs(h),y=mag(gamma)*Math.abs(k)
    if(!(mag(r.t)>1e-140&&mag(after.t)>1e-140))throw Error("Unresolved paired transmission")
    const ratio=mul(after.t,[r.t[0],-r.t[1]]).map(t=>t/dot(r.t,r.t))
    const changed=[...mul(row,ratio),row[2],row[3]]
    const endpoint=rescale(changed,gamma,after.dlogt_per_nm[j],k)
    if(!bounds.ok||x>1||y>1){bounds.ok=false;return endpoint}
    const g=r.dlogt_per_nm[i],p=r.dlogt_per_nm[j],q=after.dlogt_per_nm[j]
    const a=beta[0]*h,b=beta[1]*h
    const c=[Math.cos(a)*Math.cosh(b),-Math.sin(a)*Math.sinh(b)]
    const D=mul(r.t,[after.t[0],-after.t[1]]).map(t=>t/dot(after.t,after.t))
    // D = t(0,0)/t(h,0). Differentiating in layer j gives
    // M sin(beta*h)/beta = c*p - D*q. Bound |h*k*M|.
    const v=mul(c,p),z=mul(D,q)
    const sinc=t=>t?Math.sinh(t)/t:1
    const cross=Math.abs(k)*Math.hypot(v[0]-z[0],v[1]-z[1])/(2-sinc(x))
    const C=t=>[Math.cosh(t),t*Math.sinh(t),t*t*Math.cosh(t)]
    const S=t=>[sinc(t),Math.cosh(t),t*Math.sinh(t)]
    const d=[0,0,0]
    function term(u,v,factor){
      d[0]+=factor*u[0]*v[0]
      d[1]+=factor*(u[1]*v[0]+u[0]*v[1])
      d[2]+=factor*(u[2]*v[0]+2*u[1]*v[1]+u[0]*v[2])
    }
    if(h===-k&&beta[0]===gamma[0]&&beta[1]===gamma[1]){
      // D(f)=1+(p-g) C S-(beta^2+M) S^2 for a pure redistribution.
      // Combine complex coefficients before taking absolute values.
      const s=mul(beta,[Math.sin(a)*Math.cosh(b),Math.cos(a)*Math.sinh(b)])
      const mixed=Math.abs(h)*Math.hypot(v[0]-z[0]+s[0],v[1]-z[1]+s[1])/(2-sinc(x))
      d[0]=1
      term(C(x),S(x),Math.abs(h)*Math.hypot(p[0]-g[0],p[1]-g[1]))
      term(S(x),S(x),mixed)
    }else{
      term(C(x),C(y),1)
      term(S(x),C(y),mag(g)*Math.abs(h))
      term(C(x),S(y),mag(p)*Math.abs(k))
      term(S(x),S(y),cross)
    }
    const lower=2-d[0]
    if(!(lower>1e-8)){bounds.ok=false;return endpoint}
    const field=Math.hypot(row[0],row[1])/lower,rate=d[1]/lower
    ;[field,field*rate,field*(d[2]/lower+2*rate*rate)].forEach((v,m)=>{
      bounds.E[m]+=v/row[2]
      bounds.H[m]+=v*row[2]
    })
    return endpoint
  }
  function integrate(n){
    const bounds=steps?.map(()=>({E:[0,0,0],H:[0,0,0],ok:true}))
    const shifted=steps?.map(()=>[])
    const mutual=partial?require('./mutualslit.cjs'):null,rays=[]
    const left=[],right=[],slopes=sensitivity?[]:null
    const paths=Array.from({length:returns+1},()=>({value:[0,0],slope:[0,0],rest:0}))
    let tail=0
    const reflected=[0,0],transmitted=[0,0]
    let R=0,T=0,A=0,norm=0
    function add(out,[a,b],phi,w){
      out[0]+=w*(a*Math.cos(phi)-b*Math.sin(phi))
      out[1]+=w*(b*Math.cos(phi)+a*Math.sin(phi))
    }
    for(let i=0;i<n;i++){
      const u=16*((i+.5)/n-.5),delta=u/w,s=s0+delta/k0
      const p=Math.exp(-.5*u*u),r=film({layers:all,transmission_sensitivity:sensitivity,polarization,wavelength_nm:lambda,
        incident_n:stack.incident_n,substrate_n:stack.exit_n,angle_deg:180/Math.PI*Math.asin(s/ni)})
      const adm=m=>polarization==="s"?Math.sqrt(m*m-s*s):m*m/Math.sqrt(m*m-s*s)
      if(partial){
        rays.push(mutual.ray(stack,180/Math.PI*Math.asin(s/ni),r,p,Math.sqrt(adm(ni)),Math.sqrt(adm(ne))))
        norm+=p
        continue
      }
      if(slit){
        const a=Math.sqrt(adm(ni)),b=Math.sqrt(adm(ne)),h=Math.sqrt(p)
        if(slopes)slopes.push(r.dlogt_per_nm)
        left.push([h*r.r[0],h*r.r[1],a])
        right.push([h*b/a*r.t[0],h*b/a*r.t[1],b,p])
        // Adjacent transfers often share a donor. Keep just the last
        // intermediate stack for this ray, never across incidence angles.
        let donor,change,after
        steps?.forEach(({layer,delta_nm},j)=>{
          if(steps[j].partner){
            if(layer!==donor||delta_nm!==change){
              const layers=all.slice()
              layers[layer]={...all[layer],thickness_nm:all[layer].thickness_nm+delta_nm}
              after=film({layers,transmission_sensitivity:true,polarization,
                wavelength_nm:lambda,incident_n:stack.incident_n,substrate_n:stack.exit_n,
                angle_deg:180/Math.PI*Math.asin(s/ni)})
              donor=layer
              change=delta_nm
            }
            shifted[j].push(paired(bounds[j],right[i],r,steps[j],after))
            return
          }
          const beta=r.fields[layer].q.map(v=>k0*v)
          accumulate(bounds[j],right[i],beta,r.dlogt_per_nm[layer],delta_nm)
          shifted[j].push(rescale(right[i],beta,r.dlogt_per_nm[layer],delta_nm))
        })
      }
      add(reflected,r.r,delta*xr,p)
      add(transmitted,r.t,delta*xt,p*Math.sqrt(adm(ne)/adm(ni)))
      if(radius!==undefined){
        const {g}=plate.reflection({...stack,angle_deg:180/Math.PI*Math.asin(s/ni)})
        if(!(mag(g)<1))throw Error("Angular feedback too large")
        const weight=p*Math.sqrt(adm(ne)/adm(ni))
        let amp=mul(r.t,[1-g[0],-g[1]])
        const mismatch=k0*(Math.sqrt(ns*ns-s*s)-Math.sqrt(ns*ns-s0*s0))*radius
        for(let j=0;j<=returns;j++){
          const z=paths[j],beta=(2*j+1)*mismatch
          add(z.value,amp,delta*xt,weight)
          add(z.slope,amp,delta*xt,weight*beta)
          z.rest+=weight*mag(amp)*beta**2/2
          amp=mul(amp,g)
        }
        tail+=weight*mag(amp)/(1-mag(g))
      }
      R+=p*r.R;T+=p*r.T;A+=p*r.A;norm+=p
    }
    if(partial){
      const result=mutual.integrate(rays,stack.coherence,16/n/w,slit,xr,xt,norm)
      if(scan)result.slit_coherence=mutual.envelope(rays,16/n/w,slit,norm,scan)
      return result
    }
    let band
    if(radius!==undefined){
      // Factor out each path's central longitudinal phase. Bound the
      // remaining spectral variation by a first derivative and Taylor tail.
      let upper=0,strongest=0,drift=0
      for(const [j,z] of paths.entries()){
        const size=mag(z.value),error=mag(z.slope)+z.rest
        drift+=error+size*Math.min(2,2*j*k0*Math.sqrt(ns*ns-s0*s0)*radius)
        upper+=size+error
        strongest=Math.max(strongest,size)
      }
      upper+=tail
      drift+=2*tail
      const center=mag(transmitted)
      band=[(Math.max(0,2*strongest-upper,center-drift)/norm)**2,
        (Math.min(upper,center+drift)/norm)**2]
      if(!band.every(Number.isFinite))throw Error("Unresolved angular tolerance")
    }
    const masked={}
    if(slit)for(const [key,rows] of [["slit_R",left],["slit_T",right]]){
      const f=flux(rows,norm,key==='slit_T'?slopes:null)
      if(f.gradient)masked.slit_T_per_nm=f.gradient
      masked[key]=f.sum
      if(f.band){
        masked[key+"_shift_band"]=f.band
        masked[key+"_shift_samples"]=f.samples
        masked[key+"_shift_error"]=f.curvature
      }
    }
    if(steps){
      masked.slit_step_T=shifted.map(rows=>flux(rows,norm,null).sum)
      const factor=16/(n*w)*(slit[1]-slit[0])/(2*Math.PI*norm)
      masked.step_error=bounds.map(({E,H,ok},j)=>{
        const curvature=factor*(E[2]*H[0]+2*E[1]*H[1]+E[0]*H[2])
        const gap=curvature*(steps[j].partner?1:steps[j].delta_nm**2)/8
        return ok&&Number.isFinite(gap)?gap:null
      })
    }
    if(pair)masked.pair=require('./slitpair.cjs').combine(pair,16/n/w,right,norm,flux)
    return {...masked,...(band?{matched_T_band:band}:{}),R:R/norm,T:T/norm,A:A/norm,matched_R:(mag(reflected)/norm)**2,
      matched_T:(mag(transmitted)/norm)**2}
  }
  const coarse=integrate(samples),fine=integrate(2*samples)
  let change=Math.max(...Object.keys(fine).filter(k=>k!=='slit_coherence'&&k!=='step_error'&&k!=='slit_T_per_nm'&&k!=='pair').map(k=>Array.isArray(fine[k])?
    Math.max(...fine[k].map((v,i)=>Math.abs(v-coarse[k][i]))):Math.abs(fine[k]-coarse[k])))
  if(steps){
    // Bound the difference between the two discrete slit integrals
    // at every shared step fraction. Their chord errors can oppose.
    const initial=Math.abs(fine.slit_T-coarse.slit_T)
    fine.step_grid_gap=fine.step_error.map((e,j)=>{
      const c=coarse.step_error[j]
      const end=Math.abs(fine.slit_step_T[j]-coarse.slit_step_T[j])
      const gap=Math.max(initial,end)+c+e
      return c===null||e===null||!Number.isFinite(gap)?null:gap
    })
  }
  if(scan)change=Math.max(change,...fine.slit_coherence.samples.map((v,i)=>Math.abs(v-coarse.slit_coherence.samples[i])))
  if(sensitivity){
    fine.sensitivity_change_per_nm=Math.max(...fine.slit_T_per_nm.map((v,i)=>Math.abs(v-coarse.slit_T_per_nm[i])))
    if(!Number.isFinite(fine.sensitivity_change_per_nm))throw Error('Unresolved thickness derivative')
  }
  if(pair){
    if(fine.pair.transmission&&coarse.pair.transmission){
      const values=p=>[p.minimum,p.incident.value,p.passed.value,...p.transmission.range]
      const a=values(coarse.pair)
      change=Math.max(change,...values(fine.pair).map((v,i)=>Math.abs(v-a[i])))
    }else return {...fine,change,status:"unresolved"}
  }
  const phase_step=8/(w*samples)*(Math.abs(pair?.offset_nm??0)+2*(d+(radius??0))*edge/Math.sqrt(ns*ns-edge*edge)+Math.max(Math.abs(xr),Math.abs(xt),...(slit??[]).flatMap(x=>[0,...(shiftRange??[])].map(v=>Math.abs(x+v)))))
  if(!Number.isFinite(change+phase_step))throw Error("Angular overflow")
  return {...fine,change,phase_step,status:change<=atol&&phase_step<=Math.PI/2?"sampled":"unresolved"}
}
