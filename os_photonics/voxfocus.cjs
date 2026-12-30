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
module.exports=input=>voxfocus(input)
module.exports.solution=input=>voxfocus(input,true)
function voxfocus({device,source,power_W,focus_nm=[0,0,0],na,
  basis='x',charge=0,radial=6,azimuth=16,fields=false,matched=false,receiver},raw=false) {
  const {wavelength_nm:w,background_n:n=1}=device
  if (!(typeof source==='string'&&source.trim()&&positive(power_W)&&positive(w)&&positive(n)&&
    positive(na)&&na<=n&&['x','y','radial','azimuthal'].includes(basis)&&
    Number.isInteger(radial)&&radial>=2&&radial<=48&&Number.isInteger(azimuth)&&
    azimuth>=8&&azimuth<=192&&Number.isInteger(charge)&&2*Math.abs(charge)+4<azimuth&&
    Array.isArray(focus_nm)&&focus_nm.length===3&&focus_nm.every(Number.isFinite)&&
    typeof matched==='boolean'&&typeof fields==='boolean'&&device.direction===undefined&&device.polarization===undefined&&
    (device.task===undefined||device.task==='voxeliter')))
    throw Error('Expected a finite angular pupil, labeled power and undriven voxeliter device')
  const lambda=w/n,k=tau/lambda
  function pupilField({na,basis,charge,focus_nm},full){
    if(!(positive(na)&&na<=n&&['x','y','radial','azimuthal'].includes(basis)&&
      Number.isInteger(charge)&&2*Math.abs(charge)+4<azimuth&&
      Array.isArray(focus_nm)&&focus_nm.length===3&&focus_nm.every(Number.isFinite)))
      throw Error("Invalid pupil or sampling")
    const cos=Math.sqrt(1-(na/n)**2)
    const width=(na/n)**2/(1+cos),omega=tau*width
    if (!(width>1e-12)) throw Error('Unresolved solid angle')
    const points=[]
    function zone(a,b,name) {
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
            const [r,t]={x:[x,-y],y:[y,x],radial:[1,0],azimuthal:[0,1]}[basis]
            const p=er.map((v,i)=>[r*v+t*et[i],0])
            accumulate(A,p,charge*phi-k*dot(u,focus_nm),1/Math.sqrt(omega))
          }
          points.push({u,A,weight_sr,name})
        }
      }
    }
    zone(cos,1,'cone')
    if(full){zone(0,cos,'outer');zone(-1,0,'back')}
    const pupil=points.filter(p=>p.name==='cone')
    const incident_norm=pupil.reduce((s,p)=>s+p.weight_sr*intensity(p.A),0)
    // Keep the discrete incident power fixed as angular nodes change.
    for(const p of pupil) for(const v of p.A) for(let j=0;j<2;j++) v[j]/=Math.sqrt(incident_norm)
    function drive(position) {
      const v=unit()
      for(const {u,A,weight_sr} of pupil) accumulate(v,A,k*dot(u,position),weight_sr)
      return v
    }
    return {points,drive,omega,incident_norm}
  }
  const {points,drive,omega,incident_norm}=pupilField({na,basis,charge,focus_nm},true)
  let port,probe
  if(receiver!==undefined){
    if(!receiver||typeof receiver.source!=='string'||!receiver.source.trim()||
       !Object.keys(receiver).every(key=>['source','focus_nm','na','charge','basis','scan'].includes(key)))
      throw Error("Use labeled receiver pupil with shared angular sampling")
    port={focus_nm:[0,0,0],charge:0,...receiver}
    probe=pupilField(port,false)
  }
  const cellBound=device.cells?.length??(device.sphere?.diameter_cells??1)**3
  if((points.length+(probe?.points.length??0))*cellBound>1e7) throw Error('Reduce angular or voxel grid')
  const out=voxel.focus({...device,fields:false},drive)
  if(!out.moments) return raw?{out}:out
  const {moments,extinction_nm2,absorption_nm2,scattering_nm2,balance_error_nm2,...rest}=out
  const fraction=power_W/(lambda*lambda)
  const angular=[],power={cone:0,outer:0,back:0}
  let scatter=0
  for(const {u,A,weight_sr,name} of points) {
    const sum=unit()
    for(const m of moments) accumulate(sum,m.moment_nm3,-k*dot(u,m.center_nm),k*k)
    const along=[0,1].map(i=>dot(u,sum.map(z=>z[i])))
    const F=sum.map((v,j)=>v.map((x,i)=>x-u[j]*along[i]))
    const field=A.map(([x,y],j)=>[x-F[j][1]/lambda,y+F[j][0]/lambda])
    const watts=power_W*weight_sr*intensity(field)
    power[name]+=watts
    scatter+=fraction*weight_sr*intensity(F)
    if(fields) angular.push({direction:u,incident:A,outgoing:field,weight_sr,watts})
  }
  const absorbed_W=absorption_nm2*fraction,scattered_W=scattering_nm2*fraction
  const transmitted_W=power.cone+power.outer,reflected_W=power.back
  const reference_W_m2=fraction*1e18
  const result={...rest,source,power_W,reference_W_m2,solid_angle_sr:omega,incident_norm_error:incident_norm-1,
    incident_origin:drive([0,0,0]),absorbed_W,scattered_W,extinction_W:extinction_nm2*fraction,
    transmitted_W,reflected_W,collected_W:power.cone,
    balance_error_W:power_W-absorbed_W-transmitted_W-reflected_W,
    source_balance_error_W:balance_error_nm2*fraction,scattering_grid_change_W:scatter-scattered_W,
    cells:moments.map(({ijk,center_nm,absorption_nm2,exciting,moment_nm3})=>({ijk,center_nm,
      power_W:absorption_nm2*fraction,...(fields?{exciting,moment_nm3}:{})})),...(fields?{angular}:{})}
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
