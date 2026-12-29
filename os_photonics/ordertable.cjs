'use strict'
const beam=require('./orderbeam.cjs')
const check=(ok,msg)=>{if(!ok)throw new RangeError(msg)}
const square=([x,y])=>x*x+y*y
const pols=['p','s']
function discrepancy(a,b) {
  check(a.length===b.length,'Different order sets')
  let peak=0
  a.forEach(({m,side,...co},i)=>{
    check(m===b[i].m&&side===b[i].side,'Changed order')
    for(const p of pols) peak=Math.max(peak,Math.hypot(co[p][0]-b[i][p][0],co[p][1]-b[i][p][1]))
  })
  return peak
}

module.exports=function ordertable(input) {
  const {source,device,harmonics,slices,wavelengths_nm,amplitude_atol,solver='orderbeam'}=input
  if(solver==='conical') return require('./polarorders.cjs')(input)
  check(solver==='orderbeam'&&device.azimuth_deg===undefined,'Use solver conical for azimuth')
  const levels=a=>Array.isArray(a)&&a.length===2&&a.every(Number.isSafeInteger)&&a[0]>0&&a[0]<a[1]
  check(typeof source==='string'&&source.trim()&&levels(harmonics)&&levels(slices)&&
    Number.isFinite(amplitude_atol)&&amplitude_atol>0,'Expected source, two levels and amplitude tolerance')
  check(Array.isArray(wavelengths_nm)&&wavelengths_nm.length>=2&&
    wavelengths_nm.every((w,i)=>Number.isFinite(w)&&w>0&&(!i||w>wavelengths_nm[i-1]))&&
    wavelengths_nm.length<=128&&wavelengths_nm.length*slices[1]*(2*harmonics[1]+1)**3<=3e6,
    'Expected increasing wavelengths within scan budget')
  const {period_nm,incident_n=1,substrate_n=1,angle_deg=0}=device
  check(device.layers===undefined && ['harmonics','slices','wavelength_nm','stokes','cone']
    .every(k=>device[k]===undefined),'Use one profile and specify grids outside device')
  const maxIndex=Math.max(...[device.ridge_n,device.groove_n].map(n=>Array.isArray(n)?Math.hypot(...n):n))
  check(2*maxIndex*device.thickness_nm<slices[0]*wavelengths_nm[0],'Unresolved axial sampling')
  const kx=incident_n*Math.sin(angle_deg*Math.PI/180)
  const edges=[]
  for(const n of [incident_n,substrate_n]) for(const sign of [-1,1])
    for(let m=-harmonics[1];m<=harmonics[1];m++) if(m) {
      const w=period_nm*(sign*n-kx)/m
      if (w>0) edges.push(w)
    }
  function at(wavelength_nm) {
    function run(h,s) {
      const out=beam({...device,wavelength_nm,harmonics:h,slices:s,stokes:[1,0,0,0],
        cone:{axis:[0,0,1],na:0}})
      check(Math.abs(out.balance_error)<1e-8,'Power imbalance')
      return out.orders.map(({m,side,jones})=>({m,side,...jones}))
    }
    const orders=run(harmonics[1],slices[1])
    const fourier=discrepancy(orders,run(harmonics[0],slices[1]))
    const axial=discrepancy(orders,run(harmonics[1],slices[0]))
    const loss=Object.fromEntries(pols.map(p=>[p,1-orders.reduce((s,o)=>s+square(o[p]),0)]))
    check(pols.every(p=>loss[p]>=-1e-8),'Nonpassive order data')
    return {wavelength_nm,orders,loss,fourier,axial}
  }
  const nodes=wavelengths_nm.map(at)
  const intervals=nodes.slice(1).map((right,i)=>{
    const left=nodes[i]
    const a=left.wavelength_nm,b=right.wavelength_nm
    const cutoffs_nm=[...new Set(edges.filter(w=>w>=a&&w<=b))]
    if(cutoffs_nm.length)return {status:'cutoff',cutoffs_nm}
    const checks=[.25,.5,.75].map(t=>{
      const {wavelength_nm,orders,fourier,axial}=at(a+t*(b-a))
      const predicted=left.orders.map(({m,side,...co},j)=>{
        const interp=p=>co[p].map((v,k)=>v*(1-t)+t*right.orders[j][p][k])
        return {m,side,p:interp('p'),s:interp('s')}
      })
      return {wavelength_nm,fourier,axial,interpolation:discrepancy(orders,predicted)}
    })
    const peak=Math.max(...[left,right,...checks].flatMap(r=>[r.axial,r.fourier,r.interpolation??0]))
    return {status:peak<=amplitude_atol?'sampled':'unresolved',peak,checks}
  })
  return {schema:'os-photonics/orders/1',source,device,harmonics,slices,amplitude_atol,
    basis:'exp(-iwt), +z incidence, s=+y, p=s cross direction, sqrt power, R front T back',
    nodes,intervals}
}
