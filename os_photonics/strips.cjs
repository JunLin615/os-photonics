'use strict'
const open=require('./open2d.cjs').normalLattice
const harmonic=require('./harmonic.cjs')
const tau=2*Math.PI
const mul=([a,b],[x,y])=>[a*x-b*y,a*y+b*x]
const phase=a=>[Math.cos(a),Math.sin(a)]
const dist=([a,b],[x,y])=>Math.hypot(a-x,b-y)
const positive=x=>Number.isFinite(x)&&x>0

// Exact infinite discrete radiation kernel at each grating momentum.
// A truncated array produces a continuous spectrum, not discrete orders.
module.exports=function strips({wavelength_nm:w,pitch_nm:h,period_cells:N,ridge_cells:B,
  depth_cells:D,periods:L,polarization,ridge_n,angle_deg=0,padding_cells=5,
  pml_cells=10,pml_strength=3,rtol=1e-8,max_iterations=1200}) {
  const [n,k]=Array.isArray(ridge_n)?ridge_n:[ridge_n,0]
  if (![N,B,D,L].every(v=>Number.isSafeInteger(v)&&v>=1) || N>96 || B>N ||
      (N-B)%2 || N*L*D>65536 || (D+2)*N**3>8e6 || angle_deg!==0 ||
      !['TE','TM'].includes(polarization) || ![w,h,n].every(positive) ||
      !Number.isFinite(k)||k<0||k>=n||w<8*h*Math.max(1,Math.hypot(n,k)))
    throw Error('Use a centered resolved passive strip at normal incidence')
  const tm=polarization==='TM'
  const step=tau*h/w, normal=2*Math.asin(step/2)
  const periodic=harmonic({wavelength_nm:w,period_nm:N*h,thickness_nm:D*h,
    polarization:tm?'p':'s',fill:B/N,shift_nm:0,groove:{n:1,sigma_S_m:0},
    ridge:{n:Math.sqrt(n*n-k*k),sigma_S_m:2*n*k*tau/(376.730313668*w*1e-9)}},h,0)
  const row=Array.from({length:N*L},(_,i)=>Math.abs(i%N+.5-N/2)<B/2?[n,k]:1)
  const indices=Array.from({length:D},()=>row)
  return open({wavelength_nm:w,pitch_nm:h,indices,polarization,padding_cells,pml_cells,
    pml_strength,rtol,max_iterations,directions:4},({diagnostics,list,absorption_nm,cells})=>{
    let max_change=0
    const samples=periodic.orders.map(({m,r,t})=>{
      const x=tau*m/N, z=2*Math.asin(Math.sqrt((step/2)**2-Math.sin(x/2)**2))
      const q=Math.sqrt(1-(x/step)**2)
      function project(sign) {
        let a=0,b=0
        for (const c of list) {
          const [u,v]=mul(c.source,phase(-(x*c.x+sign*z*c.z)/step))
          a+=u
          b+=v
        }
        // Center coordinates translated to faces and ridge origin.
        const factor=(-1)**(m*(L-1))/(2*Math.sin(z)*N*L)
        const value=mul([-b*factor+(sign===1&&m===0?1:0),a*factor],phase((normal+z)*D/2))
        return value.map(v=>v*(tm?sign*q:1))
      }
      const front=project(-1),back=project(1)
      const dr=dist(front,r),dt=dist(back,t)
      max_change=Math.max(max_change,dr,dt)
      return {m,angle_deg:Math.asin(x/step)*360/tau,front,back,r,t,dr,dt}
    })
    const loss=Array(L).fill(0)
    for (const row of cells) row.forEach((c,i)=>{loss[Math.floor(i/N)]+=c.loss/(N*h)})
    const mean=absorption_nm/(N*h*L)
    return {...diagnostics,periodic_A:periodic.A,periodic_balance:periodic.discrete_balance_error,
      loss_by_period:loss,mean_loss:mean,loss_change:mean-periodic.A,max_change,samples}
  })
}
