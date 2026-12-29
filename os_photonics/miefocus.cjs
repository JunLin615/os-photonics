'use strict'
const mie=require('./mie.cjs')
const quadrature=require('./voxeliter.cjs').quadrature
const tau=2*Math.PI

// m=0 vector harmonics reduce to one normalized associated Legendre
// function. A meridional pupil excites electric multipoles, an azimuthal
// pupil magnetic ones. The sharp pupil edge stays in the direct field.
module.exports=function miefocus({wavelength_nm,radius_nm,n,background_n=1,source,power_W,
  na,basis='radial',max_order,nodes=32}) {
  if (!(typeof source==='string'&&source.trim()&&Number.isFinite(power_W)&&power_W>0&&
    Number.isFinite(na)&&na>0&&na<=background_n&&['radial','azimuthal'].includes(basis)&&
    Number.isInteger(nodes)&&nodes>=4&&nodes<=192)) throw Error('Invalid focused sphere')
  const {terms,estimated_order}=mie({wavelength_nm,radius_nm,n,background_n,max_order,angles_deg:[]})
  const end=Math.asin(na/background_n),omega=2*tau*Math.sin(end/2)**2
  const norm=1/Math.sqrt(omega)
  function at(theta) {
    let prev=0,p=1
    return terms.map(({l})=>{
      const value=Math.sin(theta)*p*Math.sqrt((2*l+1)/(2*tau*l*(l+1)))
      const next=((2*l+1)*Math.cos(theta)*p-(l+1)*prev)/l
      prev=p
      p=next
      return value
    })
  }
  const q=quadrature(nodes)
  function zone(a,b) {
    return q.map(({mu,weight})=>{
      const theta=a+(mu+1)*(b-a)/2
      return {functions:at(theta),solid:tau*weight*(b-a)/2*Math.sin(theta)}
    })
  }
  const pupil=zone(0,end)
  let scattered_W=0,absorbed_W=0,extinction_W=0
  const modes=terms.map((term,j)=>{
    const coefficient=pupil.reduce((s,v)=>s+v.functions[j]*v.solid*norm,0)
    const electric=basis==='radial'
    const [x,y]=electric?term.a:term.b
    const loss=electric?term.electric_loss:term.magnetic_loss
    const weight=4*power_W*coefficient**2
    const scattering=weight*(x*x+y*y),absorption=weight*loss
    scattered_W+=scattering
    absorbed_W+=absorption
    extinction_W+=weight*x
    return {l:term.l,coefficient,scattered:[-2*coefficient*x,-2*coefficient*y],
      scattering_W:scattering,absorption_W:absorption}
  })
  function power(region,initial) {
    return power_W*region.reduce((s,{functions,solid})=>{
      let x=initial,y=0
      for(let j=0;j<modes.length;j++) {
        x+=functions[j]*modes[j].scattered[0]
        y+=functions[j]*modes[j].scattered[1]
      }
      return s+solid*(x*x+y*y)
    },0)
  }
  const reflected_W=power(zone(Math.PI/2,Math.PI),0)
  const collected_W=power(pupil,norm)
  const transmitted_W=collected_W+power(zone(end,Math.PI/2),0)
  return {source,basis,power_W,nodes,estimated_order,max_order:terms.length,modes,
    reflected_W,collected_W,transmitted_W,scattered_W,absorbed_W,extinction_W,
    balance_error_W:power_W-transmitted_W-reflected_W-absorbed_W,
    modal_error_W:extinction_W-scattered_W-absorbed_W}
}
