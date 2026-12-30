'use strict'
const voxel=require('./voxeliter.cjs')
const tau=2*Math.PI
const unit=()=>[[0,0],[0,0],[0,0]]
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2]
const intensity=u=>u.reduce((s,[x,y])=>s+x*x+y*y,0)
function accumulate(v,u,angle,scale) {
  const c=scale*Math.cos(angle),s=scale*Math.sin(angle)
  for(let j=0;j<3;j++) {
    const [x,y]=u[j]
    v[j][0]+=c*x-s*y
    v[j][1]+=s*x+c*y
  }
}
const positive=x=>Number.isFinite(x)&&x>0
const firstMoment=require('./dipoleMoment.cjs')
function validBasis(basis){
  if(['x','y','radial','azimuthal'].includes(basis))return true
  return Array.isArray(basis)&&basis.length===2&&basis.every(z=>
    Array.isArray(z)&&z.length===2&&z.every(Number.isFinite))&&
    Math.abs(Math.hypot(...basis.flat())-1)<1e-12
}

module.exports=input=>voxfocus(input)
module.exports.solution=input=>voxfocus(input,true)
function voxfocus({device,source,power_W,focus_nm=[0,0,0],na,inner_na=0,
  basis='x',charge=0,radial=6,azimuth=16,fields=false,matched=false,momentum=false,receiver,detector},raw=false) {
  const {wavelength_nm:w,background_n:n=1}=device
  if (!(typeof source==='string'&&source.trim()&&positive(power_W)&&positive(w)&&positive(n)&&
    positive(na)&&na<=n&&validBasis(basis)&&
    Number.isInteger(radial)&&radial>=2&&radial<=48&&Number.isInteger(azimuth)&&
    azimuth>=8&&azimuth<=192&&Number.isInteger(charge)&&2*Math.abs(charge)+4<azimuth&&
    Array.isArray(focus_nm)&&focus_nm.length===3&&focus_nm.every(Number.isFinite)&&
    typeof matched==='boolean'&&typeof fields==='boolean'&&device.direction===undefined&&device.polarization===undefined&&
    (device.task===undefined||device.task==='voxeliter')))
    throw Error('Expected a finite angular pupil, labeled power and undriven voxeliter device')
  const lambda=w/n,k=tau/lambda
  let table
  function pupilField({na,inner_na=0,basis,charge,focus_nm},full){
    if(!(positive(na)&&na<=n&&Number.isFinite(inner_na)&&inner_na>=0&&inner_na<na&&validBasis(basis)&&
      Number.isInteger(charge)&&2*Math.abs(charge)+4<azimuth&&
      Array.isArray(focus_nm)&&focus_nm.length===3&&focus_nm.every(Number.isFinite)))
      throw Error("Invalid pupil or sampling")
    const cos=Math.sqrt(1-(na/n)**2)
    const top=Math.sqrt(1-(inner_na/n)**2)
    const width=((na-inner_na)/n)*(na/n+inner_na/n)/(top+cos),omega=tau*width
    if (!(width>1e-12)) throw Error('Unresolved solid angle')
    const points=[]
    function zone(a,b,name,output=points) {
      if(b<=a) return
      for (const q of voxel.quadrature(radial)) {
        const angle=Math.acos(a)-Math.acos(b)
        const theta=Math.acos(b)+angle*(q.mu+1)/2
        const mu=Math.cos(theta),st=Math.sin(theta)
        const weight_sr=q.weight*angle*st*tau/(2*azimuth)
        for(let j=0;j<azimuth;j++) {
          const phi=tau*j/azimuth,x=Math.cos(phi),y=Math.sin(phi)
          const u=[st*x,st*y,mu],A=unit()
          if(name==='cone') {
            const er=[mu*x,mu*y,-st],et=[-y,x,0]
            let p
            if(Array.isArray(basis)){
              const [a,b]=basis
              p=er.map((v,i)=>a.map((h,j)=>
                (x*h+y*b[j])*v+(x*b[j]-y*h)*et[i]))
            }else{
              const [r,t]={x:[x,-y],y:[y,x],radial:[1,0],azimuthal:[0,1]}[basis]
              p=er.map((v,i)=>[r*v+t*et[i],0])
            }
            accumulate(A,p,charge*phi-k*dot(u,focus_nm),1/Math.sqrt(omega))
          }
          output.push({u,A,weight_sr,name})
        }
      }
    }
    zone(cos,top,'cone')
    if(full){zone(top,1,'central');zone(0,cos,'outer');zone(-1,0,'back')}
    const pupil=points.filter(p=>p.name==='cone')
    const incident_norm=pupil.reduce((s,p)=>s+p.weight_sr*intensity(p.A),0)
    // Keep the discrete incident power fixed as angular nodes change.
    for(const p of pupil) for(const v of p.A) for(let j=0;j<2;j++) v[j]/=Math.sqrt(incident_norm)
    function drive(position) {
      const v=unit()
      for(const {u,A,weight_sr} of pupil) accumulate(v,A,k*dot(u,position),weight_sr)
      return v
    }
    const detected=[]
    if(full&&detector!==undefined){
      const {side,na:outer,inner_na:inner=0}=detector??{}
      if(!(['forward','backward'].includes(side)&&Number.isFinite(outer)&&
        Number.isFinite(inner)&&inner>=0&&inner<outer&&outer<=n&&
        Object.keys(detector).every(x=>['side','na','inner_na','coating','power_table','vignetting'].includes(x))))
        throw Error('Invalid angular detector')
      const a=Math.sqrt(1-(outer/n)**2),b=Math.sqrt(1-(inner/n)**2)
      if(!(b-a>1e-12))throw Error('Unresolved detector width')
      if(detector.power_table!==undefined)table=require('./angularPower.cjs')(detector,n,w)
      const cuts=[a,...(table?.cuts??[]),b].sort((x,y)=>x-y)
      if(cuts.length*radial*azimuth>100000)throw Error('Reduce detector samples')
      for(let j=1;j<cuts.length;j++){
        const l=cuts[j-1],h=cuts[j]
        if(!(h-l>1e-12))throw Error('Unresolved detector ring width')
        if(side==='backward')zone(-h,-l,'back',detected)
        else{
          zone(l,Math.min(h,cos),'outer',detected)
          zone(Math.max(l,cos),Math.min(h,top),'cone',detected)
          zone(Math.max(l,top),h,'central',detected)
        }
      }
      for(const p of detected)for(const v of p.A)for(let j=0;j<2;j++)v[j]/=Math.sqrt(incident_norm)
    }
    return {points,drive,omega,incident_norm,detected}
  }
  const {points,drive,omega,incident_norm,detected}=pupilField({na,inner_na,basis,charge,focus_nm},true)
  let port,probe
  if(receiver!==undefined){
    if(!receiver||typeof receiver.source!=='string'||!receiver.source.trim()||
       !Object.keys(receiver).every(key=>['source','focus_nm','na','inner_na','charge','basis','scan'].includes(key)))
      throw Error("Use labeled receiver pupil with shared angular sampling")
    port={focus_nm:[0,0,0],charge:0,...receiver}
    probe=pupilField(port,false)
  }
  const cellBound=device.cells?.length??(device.sphere?.diameter_cells??1)**3
  if((points.length+detected.length+(probe?.points.length??0))*cellBound>1e7) throw Error('Reduce angular or voxel grid')
  if(typeof momentum!=='boolean'||(momentum&&(n!==1||cellBound>256)))
    throw Error("momentum requires vacuum and at most 256 candidate sites")
  const out=voxel.focus({...device,fields:false},drive)
  if(!out.moments) return raw?{out}:out
  const {moments,extinction_nm2,absorption_nm2,scattering_nm2,balance_error_nm2,...rest}=out
  const fraction=power_W/(lambda*lambda)
  const angular=[],power={central:0,cone:0,outer:0,back:0}
  const removed=[0,0,0],angularFirst=[0,0,0]
  let scatter=0
  function outgoing(u,A){
    const sum=unit()
    for(const m of moments) accumulate(sum,m.moment_nm3,-k*dot(u,m.center_nm),k*k)
    const along=[0,1].map(i=>dot(u,sum.map(z=>z[i])))
    const F=sum.map((v,j)=>v.map((x,i)=>x-u[j]*along[i]))
    const field=A.map(([x,y],j)=>[x-F[j][1]/lambda,y+F[j][0]/lambda])
    return {F,field}
  }
  for(const {u,A,weight_sr,name} of points) {
    const {F,field}=outgoing(u,A)
    const watts=power_W*weight_sr*intensity(field)
    power[name]+=watts
    scatter+=fraction*weight_sr*intensity(F)
    if(momentum){
      const work=A.reduce((v,[x,y],j)=>v+x*F[j][1]-y*F[j][0],0)
      const ds=fraction*weight_sr*intensity(F)
      for(let l=0;l<3;l++){
        removed[l]+=u[l]*work*2*power_W*weight_sr/lambda
        angularFirst[l]+=u[l]*ds
      }
    }
    if(fields) angular.push({direction:u,incident:A,outgoing:field,weight_sr,watts})
  }
  const absorbed_W=absorption_nm2*fraction,scattered_W=scattering_nm2*fraction
  const transmitted_W=power.cone+power.central+power.outer,reflected_W=power.back
  const reference_W_m2=fraction*1e18
  const result={...rest,source,power_W,reference_W_m2,solid_angle_sr:omega,incident_norm_error:incident_norm-1,
    incident_origin:drive([0,0,0]),absorbed_W,scattered_W,extinction_W:extinction_nm2*fraction,
    transmitted_W,reflected_W,collected_W:power.cone,central_W:power.central,inner_na,
    balance_error_W:power_W-absorbed_W-transmitted_W-reflected_W,
    source_balance_error_W:balance_error_nm2*fraction,scattering_grid_change_W:scatter-scattered_W,
    cells:moments.map(({ijk,center_nm,absorption_nm2,exciting,moment_nm3})=>({ijk,center_nm,
      power_W:absorption_nm2*fraction,...(fields?{exciting,moment_nm3}:{})})),...(fields?{angular}:{})}
  if(momentum){
    const exact=firstMoment(moments,k).map(x=>x*fraction)
    const force_N=removed.map((x,l)=>(x-exact[l])/299792458)
    const change=Math.hypot(...exact.map((x,l)=>x-angularFirst[l]))/299792458
    if(!force_N.every(Number.isFinite)||!Number.isFinite(change))throw Error("unresolved force")
    result.momentum={force_N,extinction_first_W:removed,scattering_first_W:exact,
      angular_first_W:angularFirst,recoil_grid_change_N:change}
  }
  if(detector){
    const d={inner_na:0,...detector,direct_W:0,scattered_W:0,interference_W:0,
      power_W:0,meridional_W:0,azimuthal_W:0}
    const local=[0,0,0,0],collimated=[0,0,0,0],sign=d.side==='forward'?1:-1
    function addStokes(S,a,b,p){
      const A=a[0]**2+a[1]**2,B=b[0]**2+b[1]**2
      S[0]+=p*(A+B)
      S[1]+=p*(A-B)
      S[2]+=2*p*(a[0]*b[0]+a[1]*b[1])
      S[3]+=2*p*(a[1]*b[0]-a[0]*b[1])
    }
    const stack=d.coating,cache=new Map(),mask=d.vignetting
    if(mask!==undefined&&(!stack||!mask||typeof mask.source!=='string'||!mask.source.trim()||
      !Number.isFinite(mask.max_lost_fraction)||mask.max_lost_fraction<0||mask.max_lost_fraction>=1||
      !Object.keys(mask).every(k=>['source','max_lost_fraction'].includes(k))))
      throw Error('Require a coating and sourced incident-power loss budget below one')
    const bands=new Map()
    const filtered={reflected_W:0,absorbed_W:0,local_stokes_W:[0,0,0,0],collimated_stokes_W:[0,0,0,0]}
    if(stack!==undefined){
      if(!stack||typeof stack.source!=='string'||!stack.source.trim()||
        !positive(stack.substrate_n)||stack.substrate_n<n||
        !Array.isArray(stack.layers)||stack.layers.length>256||
        !Object.keys(stack).every(key=>['source','substrate_n','layers'].includes(key))||
        !stack.layers.every(l=>l&&Object.keys(l).every(key=>['n','thickness_nm'].includes(key))))
        throw Error('Expected sourced isotropic detector film and propagating exit')
    }
    function transmit(z,channel,p){
      const watts=p*(z[0]**2+z[1]**2)
      filtered.reflected_W+=watts*channel.R
      filtered.absorbed_W+=watts*channel.A
      const [x,y]=channel.t
      if(channel.T===0)return [0,0]
      const scale=Math.sqrt(channel.T)/Math.hypot(x,y)
      return [scale*(x*z[0]-y*z[1]),scale*(y*z[0]+x*z[1])]
    }
    for(const {u,A,weight_sr} of detected){
      const {F,field}=outgoing(u,A)
      const p=power_W*weight_sr
      d.direct_W+=p*intensity(A)
      d.scattered_W+=fraction*weight_sr*intensity(F)
      d.interference_W+=2*p/lambda*A.reduce((v,[x,y],j)=>v-x*F[j][1]+y*F[j][0],0)
      d.power_W+=p*intensity(field)
      const s=Math.hypot(u[0],u[1]),x=u[0]/s,y=u[1]/s
      const a=[0,1].map(j=>u[2]*(x*field[0][j]+y*field[1][j])-s*field[2][j])
      const b=[0,1].map(j=>-y*field[0][j]+x*field[1][j])
      d.azimuthal_W+=p*(b[0]**2+b[1]**2)
      d.meridional_W+=p*(a[0]**2+a[1]**2)
      addStokes(local,a,b,p)
      // Rotate the ray to +/- z about e_phi. Both exit bases are right handed.
      function rotate(S,h,g){
        addStokes(S,h.map((v,j)=>sign*x*v-y*g[j]),h.map((v,j)=>y*v+sign*x*g[j]),p)
      }
      rotate(collimated,a,b)
      if(table)table.add(Math.abs(u[2]),x,y,a,b,p)
      if(stack){
        const mu=Math.abs(u[2])
        if(!cache.has(mu)){
          const pair=['p','s'].map(polarization=>require('./film.cjs')({
            ...stack,incident_n:n,wavelength_nm:w,angle_deg:Math.acos(mu)*360/tau,polarization}))
          cache.set(mu,pair)
        }
        const [tm,te]=cache.get(mu)
        const h=transmit(a,tm,p),g=transmit(b,te,p)
        if(mask){
          if(!bands.has(mu))bands.set(mu,{angle_deg:Math.acos(mu)*360/tau,incident_W:0,transmitted_W:0})
          const band=bands.get(mu)
          band.incident_W+=p*intensity([a,b])
          band.transmitted_W+=p*intensity([h,g])
        }
        addStokes(filtered.local_stokes_W,h,g,p)
        rotate(filtered.collimated_stokes_W,h,g)
      }
    }
    if(stack){
      filtered.transmitted_W=filtered.collimated_stokes_W[0]
      filtered.balance_error_W=d.power_W-filtered.transmitted_W-filtered.reflected_W-filtered.absorbed_W
      if(![filtered.balance_error_W,...filtered.collimated_stokes_W].every(Number.isFinite))
        throw Error('Unresolved detector coating')
      if(mask)filtered.vignetting=vignette([...bands.values()],mask.max_lost_fraction)
      d.filtered=filtered
    }
    if(table)d.power_only=table.result()
    result.detector={...d,local_stokes_W:local,collimated_stokes_W:collimated}
  }
  if(matched){
    const forward=[0,0],reverse=[0,0]
    const scale=k*k/lambda
    for(const {center_nm,moment_nm3} of moments){
      const input=drive(center_nm)
      for(let j=0;j<3;j++){
        const [x,y]=input[j],[a,b]=moment_nm3[j]
        forward[0]-=scale*(x*b-y*a)
        forward[1]+=scale*(x*a+y*b)
        reverse[0]-=scale*(x*b+y*a)
        reverse[1]+=scale*(x*a-y*b)
      }
    }
    result.matched=require('./focusMode.cjs')(power_W,result.extinction_W,forward,reverse)
  }
  if(probe){
    // The actual receive mode is the time reverse of the probe.
    let real=0,imag=0
    for(const {center_nm,moment_nm3} of moments){
      const E=probe.drive(center_nm)
      for(let j=0;j<3;j++){
        const [x,y]=E[j],[a,b]=moment_nm3[j]
        real-=x*b+y*a
        imag+=x*a-y*b
      }
    }
    const amplitude=[real,imag].map(x=>x*k*k/lambda)
    const watts=power_W*Math.hypot(...amplitude)**2
    if(!Number.isFinite(watts))throw Error("Unresolved receive power")
    result.receiver={...port,amplitude,power_W:watts,incident_norm_error:probe.incident_norm-1}
    if(port.scan!==undefined){
      if(!Array.isArray(port.scan?.half_span_nm))throw Error("Expected receive scan span")
      const terms=probe.points.map(({u,A,weight_sr})=>{
        const sum=unit()
        for(const m of moments)accumulate(sum,m.moment_nm3,k*dot(u,m.center_nm),k*k/lambda)
        let x=0,y=0
        for(let j=0;j<3;j++){
          const [a,b]=A[j],[c,d]=sum[j]
          x-=weight_sr*(a*d+b*c)
          y+=weight_sr*(a*c-b*d)
        }
        return [x,y,-k*dot(u,port.scan.half_span_nm)]
      })
      result.receiver.scan=require('./receivescan.cjs')(port.scan,terms,power_W)
      const scan=result.receiver.scan
      scan.continuous_pupil=require('./receivecone.cjs')(port,probe,moments,k,lambda,n,radial,azimuth,power_W,scan,
        {na,basis,charge,focus_nm},{omega,incident_norm},device,out.residual)
      if(port.scan.exposure!==undefined)
        scan.exposure=require("./receivegate.cjs")(port.scan.exposure,terms,power_W,scan)
    }
  }
  return raw?{out,result}:result
}

// Retain the lowest (or highest) local transmission bands until the
// minimum accepted incident power is met. Any extra power would pull
// the ratio back toward the full aperture. One fractional ring suffices.
function vignette(rows,loss){
  const total=rows.reduce((s,r)=>s+r.incident_W,0)
  if(!total)return {status:'dark',rows}
  const target=(1-loss)*total
  const order=rows.map((r,i)=>i).filter(i=>rows[i].incident_W>0)
  const rate=i=>rows[i].transmitted_W/rows[i].incident_W
  order.sort((a,b)=>rate(a)-rate(b))
  function take(indices){
    const keep=rows.map(()=>0)
    let received=0,transmitted=0
    for(const i of indices){
      const r=rows[i]
      keep[i]=loss===0?1:Math.min(1,Math.max(0,(target-received)/r.incident_W))
      received+=keep[i]*r.incident_W
      transmitted+=keep[i]*r.transmitted_W
    }
    if(!(received>0&&Math.abs(received-target)<=1e-12*target))
      throw Error('Unresolved retained power')
    return {keep,incident_W:received,transmitted_W:transmitted,fraction:transmitted/received}
  }
  const low=take(order),high=take(order.reverse())
  return {status:'bounded',rows,low,high}
}
