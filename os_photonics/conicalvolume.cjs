'use strict'
// Midpoint cells in x and pairs of Simpson panels in z.
// Optical x=0 is the period center, z=0 the first coating plane.
module.exports=function volume({shape,length_y_m:length,center_m:center,loss_atol},
    {P,profiles,incident,source,nz}) {
  const check=(ok,msg)=>{if(!ok)throw Error(msg)}
  const depth=profiles.reduce((s,l)=>s+l.thickness_nm,0)
  check(Array.isArray(shape)&&shape.length===2&&shape.every(v=>Number.isInteger(v)&&v>=1&&v<=256)&&
    Array.isArray(center)&&center.length===3&&center.every(Number.isFinite)&&
    Number.isFinite(length)&&length>0&&Number.isFinite(loss_atol)&&loss_atol>=0,'Invalid receiver or loss_atol')
  const [X,Z]=shape,L=P*1e-9,H=depth*1e-9
  const spacing_m=[L/X,length,H/Z]
  const origin_m=center.map((x,i)=>x-[L,length,H][i]/2)
  const incident_W=incident*length*L
  const cell=spacing_m.reduce((a,b)=>a*b)
  check([incident_W,cell].every(x=>Number.isFinite(x)&&x>0)&&
    origin_m.every((x,i)=>x+spacing_m[i]>x),'Unresolved receiver scale')
  const power_W=Array(X*Z).fill(0)
  let moment=0,mapped=0
  function overlaps(a,b,fn) {
    for(let j=Math.floor(a);j<Math.ceil(b);j++) {
      const f=(Math.min(j+1,b)-Math.max(j,a))/(b-a)
      if(f>0) fn(j,f)
    }
  }
  function layer(top,d) {
    const rows=Array.from({length:nz+1},()=>Array(X).fill(0))
    function add(j,x,width,density) {
      const a=(x+.5)*X,b=a+width*X
      check(b>a,'Unresolved stripe width')
      const p=density*width*L*length
      overlaps(a,b,(i,f)=>{ rows[j][(i%X+X)%X]+=f*p })
    }
    function finish() {
      const dz=d*1e-9/nz
      for(let j=0;j<nz;j+=2) {
        const a=Z*(top+d*j/nz)/depth,b=Z*(top+d*(j+2)/nz)/depth
        check(b>a,'Unresolved layer')
        for(let i=0;i<X;i++) {
          const p=rows[j][i],q=rows[j+1][i],r=rows[j+2][i]
          const watts=dz*(p+4*q+r)/3
          moment+=watts*((top-depth/2)*1e-9+(j+1)*dz)+dz*dz*(r-p)/3
          overlaps(a,b,(k,f)=>{
            const z=Math.max(0,Math.min(Z-1,k))
            power_W[z*X+i]+=watts*f
            mapped+=watts*f*((z+.5)*H/Z-H/2)
          })
        }
      }
    }
    // Each fraction is integrated across the period and
    // over its optical panel, with its first moment about panel center.
    function distribute(fractions,centered_nm,stripes) {
      const n=fractions.length
      for(let j=0;j<n;j++) {
        const a=Z*(top+d*j/n)/depth,b=Z*(top+d*(j+1)/n)/depth
        const watts=incident_W*fractions[j]
        check(b>a&&watts>=0,'Unresolved uniform panel')
        moment+=1e-9*(watts*(top-depth/2+d*(j+.5)/n)+incident_W*centered_nm[j])
        overlaps(a,b,(k,f)=>{
          const z=Math.max(0,Math.min(Z-1,k))
          for(let i=0;i<X;i++)power_W[z*X+i]+=(stripes?incident_W*stripes[j][i]:watts)*f/X
          mapped+=watts*f*((z+.5)*H/Z-H/2)
        })
      }
    }
    return {add,finish,distribute}
  }
  function finish(layers) {
    const total_W=power_W.reduce((a,b)=>a+b,0)
    const layer_W=layers.map(l=>incident_W*l.volume_A)
    const mapping_error_W=total_W-layer_W.reduce((a,b)=>a+b,0)
    const flux_l1_W=incident_W*layers.reduce((s,l)=>s+Math.abs(l.volume_error),0)
    const generation_W_m3=power_W.map(v=>v/cell)
    check(Math.abs(mapping_error_W)<=1e-10*incident_W&&generation_W_m3.every(Number.isFinite)&&
      [moment,mapped,flux_l1_W].every(Number.isFinite),'Power or moment mapping error')
    const resolved=flux_l1_W<=loss_atol*incident_W
    return {source,half_cell_W:null,power_W:resolved?power_W:null,incident_W,total_W,layer_W,mapping_error_W,flux_l1_W,loss_atol,
      centroid_z_m:total_W?center[2]+moment/total_W:null,
      shift_z_m:total_W?(mapped-moment)/total_W:null,
      status:resolved?'mapped':'flux_unresolved',
      grid:resolved?{frame:'bench',origin_m,spacing_m,shape:[X,1,Z],generation_W_m3}:null}
  }
  return {layer,finish}
}
