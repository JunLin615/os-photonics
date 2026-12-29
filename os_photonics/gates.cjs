'use strict'
// Integrate products of two finite Fourier series analytically. Frequencies
// need lags through N-1, including beats above the sampled Nyquist limit.
function beats(x,y){
  const rows=[]
  for(let d=0;d<x.length;d++){
    let re=0,im=0
    for(let k=d;k<x.length;k++){
      const [a,b]=x[k],[c,f]=y[k-d]
      re+=a*c+b*f
      im+=b*c-a*f
    }
    rows.push([re,im])
  }
  return rows
}

module.exports=function gates(spectrum,period_fs,gates_fs,polar=false){
  if(!Array.isArray(gates_fs)||!gates_fs.length||gates_fs.length>256||
      gates_fs.some(w=>!Array.isArray(w)||w.length!==2||!w.every(Number.isFinite)||
        !(w[0]<w[1]&&w[0]>=-period_fs/2&&w[1]<=period_fs/2)))
    throw Error("Use 1 to 256 positive gates within the centered period in fs")
  const X=polar?spectrum.map(row=>row[0]):spectrum
  const Y=polar?spectrum.map(row=>row[1]):null
  const xx=beats(X,X),yy=polar&&beats(Y,Y),xy=polar&&beats(X,Y),yx=polar&&beats(Y,X)
  return gates_fs.map(([a,b])=>{
    const fraction=(b-a)/period_fs,center=(a+b)/(2*period_fs)
    let x=xx[0][0],y=polar?yy[0][0]:0
    let u=polar?xy[0][0]:0,v=polar?xy[0][1]:0
    for(let d=1;d<spectrum.length;d++){
      const z=Math.PI*d*fraction,angle=2*Math.PI*d*center
      const sinc=fraction===1?0:z===0?1:Math.sin(z)/z
      const r=sinc*Math.cos(angle),s=sinc*Math.sin(angle)
      // Lag +d carries exp(-i angle), lag -d its conjugate.
      x+=2*(r*xx[d][0]+s*xx[d][1])
      if(polar){
        y+=2*(r*yy[d][0]+s*yy[d][1])
        u+=r*(xy[d][0]+yx[d][0])+s*(xy[d][1]+yx[d][1])
        v+=r*(xy[d][1]-yx[d][1])+s*(yx[d][0]-xy[d][0])
      }
    }
    const energy_J_m=(x+y)*fraction
    const stokes_J_m=polar?[energy_J_m,(x-y)*fraction,2*u*fraction,2*v*fraction]:undefined
    const incoherent_J_m=(xx[0][0]+(polar?yy[0][0]:0))*fraction
    const unresolved=energy_J_m<0||polar&&Math.hypot(...stokes_J_m.slice(1))>energy_J_m+1e-10*incoherent_J_m
    return {range_fs:[a,b],energy_J_m,stokes_J_m,incoherent_J_m,
      status:unresolved?"numerical_failure":energy_J_m<1e-11*incoherent_J_m?"cancellation_limited":"integrated"}
  })
}
