'use strict'

// Fourier-Galerkin x, analytic z propagation for a 1D lamellar stack.
// Complex matrices have [real,imag] entries and retain both incident columns.
const reduce=require('./block.cjs')
const pi=Math.PI, Z=[0,0], O=[1,0]
const array=(n,f)=>Array.from({length:n},(_,i)=>f(i))
const mat=(n,m,f)=>array(n,i=>array(m,j=>f(i,j)))
const eye=n=>mat(n,n,(i,j)=>i===j?O:Z)
const add=([a,b],[c,d])=>[a+c,b+d]
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c]
const scale=([a,b],v)=>[a*v,b*v]
const abs2=([a,b])=>a*a+b*b
const reciprocal=([a,b])=>scale([a,-b],1/(a*a+b*b))
const map=(A,f)=>A.map((r,i)=>r.map((z,j)=>f(z,i,j)))
const sum=(A,B,s=1)=>map(A,(z,i,j)=>add(z,scale(B[i][j],s)))
const norm=A=>Math.max(...A.map(r=>r.reduce((s,v)=>s+Math.hypot(...v),0)))
function product(A,B) {
  return mat(A.length,B[0].length,(i,j)=>{
    let x=0,y=0
    for (let k=0;k<B.length;k++) {
      const a=A[i][k], b=B[k][j]
      x+=a[0]*b[0]-a[1]*b[1]
      y+=a[0]*b[1]+a[1]*b[0]
    }
    return [x,y]
  })
}
function check(ok,message) {
  if (!ok) throw new RangeError(message)
}
function inverse(A) {
  const I=eye(A.length)
  const X=reduce(A.map((row,i)=>row.concat(I[i],[Z]))).map(row=>row.slice(0,A.length))
  check(norm(A)*norm(X)<1e10,'Ill-conditioned modal solve')
  return X
}
function epsilon(n) {
  if (Number.isFinite(n)) n=[n,0]
  check(Array.isArray(n) && n.length===2 && n.every(Number.isFinite) &&
    n[0]>0 && n[1]>=0,'Use passive index n or [n,k]')
  return mul(n,n)
}

// For state [E=(Ex,Ey), g=Z0(Hy,-Hx)], d/d(k0 z) = i [0 A; B 0].
// Normal displacement is continuous through vertical lamellar walls.
function generator({fill,shift_nm=0,ridge_n,groove_n},period,K) {
  check(Number.isFinite(fill) && fill>=0 && fill<=1 && Number.isFinite(shift_nm),
    'Require fill in [0,1] and finite shift_nm')
  const n=K.length, ridge=epsilon(ridge_n), groove=epsilon(groove_n)
  function convolution(a,b) {
    return mat(n,n,(i,j)=>{
      const m=i-j
      if (!m) return add(scale(a,fill),scale(b,1-fill))
      if (fill===0 || fill===1) return Z
      const phi=-2*pi*m*((shift_nm%period)/period)
      return scale(mul(add(a,scale(b,-1)),[Math.cos(phi),Math.sin(phi)]),Math.sin(pi*m*fill)/(pi*m))
    })
  }
  const eps=convolution(ridge,groove)
  const normal=inverse(convolution(reciprocal(ridge),reciprocal(groove)))
  const longitudinal=inverse(eps)
  const A=mat(2*n,2*n,(i,j)=>{
    const x=K[i%n][i<n?0:1], y=K[j%n][j<n?0:1]
    return add(i===j?O:Z,scale(longitudinal[i%n][j%n],-x*y))
  })
  const B=mat(2*n,2*n,(i,j)=>{
    const u=i%n, v=j%n
    const x=i<n?-K[u][1]:K[u][0], y=j<n?-K[v][1]:K[v][0]
    const e=(i<n)===(j<n)?(i<n?normal:eps)[u][v]:Z
    return add(e,u===v?[-x*y,0]:Z)
  })
  return {A,B,normal,longitudinal}
}

// Exponentiate a bounded short step. Convert to f=(E+g)/2,b=(E-g)/2
// and double by interface elimination to avoid growing evanescent products.
function slab({A,B},length) {
  const n=A.length, I=eye(n)
  const count=Math.max(0,Math.ceil(Math.log2(2*length*Math.max(norm(A),norm(B)))))
  check(count<=28,'Unresolved phase scale')
  const h=length*2**(-count)
  // G=[0 C; D 0]. Every even power is block diagonal and
  // every odd power is block off-diagonal. Keep the two nonzero
  // blocks of G^j/j!, without changing the summation order.
  const rotation=([x,y])=>[-h*y,h*x]
  const C=map(A,rotation), D=map(B,rotation)
  let top=I,bottom=I
  let ee=I,gg=I,eg=mat(n,n,()=>Z),ge=eg
  for(let j=1;j<=16;j++){
    const next=map(product(C,bottom),z=>scale(z,1/j))
    bottom=map(product(D,top),z=>scale(z,1/j))
    top=next
    if(j%2){
      eg=sum(eg,top)
      ge=sum(ge,bottom)
    }else{
      ee=sum(ee,top)
      gg=sum(gg,bottom)
    }
  }
  function block(a,b) {
    return mat(n,n,(i,j)=>scale(add(add(ee[i][j],scale(eg[i][j],b)),
      add(scale(ge[i][j],a),scale(gg[i][j],a*b))),0.5))
  }
  const M=block(1,-1)
  let tb=inverse(block(-1,-1))
  let r=map(product(tb,block(-1,1)),z=>scale(z,-1))
  let t=sum(block(1,1),product(M,r)), rb=product(M,tb)
  for (let j=0;j<count;j++) {
    const H=inverse(sum(I,product(rb,r),-1))
    const P=product(H,t), Q=product(H,product(rb,tb))
    const R=sum(r,product(tb,product(r,P)))
    const T=product(tb,sum(tb,product(r,Q)))
    rb=sum(rb,product(t,Q))
    t=product(t,P)
    r=R
    tb=T
  }
  return {r,t,rb,tb,count}
}

const gram=M=>mat(2,2,(i,j)=>M.reduce((v,row)=>
  add(v,mul([row[i][0],-row[i][1]],row[j])),Z))

function exterior(n,K) {
  const N=K.length
  const q=K.map(([x,y])=>{
    const a=n*n-x*x-y*y
    check(Math.abs(a)>1e-12,'Grazing order unresolved')
    return a>0?[Math.sqrt(a),0]:[0,Math.sqrt(-a)]
  })
  const Y=mat(2*N,2*N,(i,j)=>{
    if (i%N!==j%N) return Z
    const k=K[i%N], z=q[i%N]
    return add(i===j?z:Z,scale(reciprocal(z),k[i<N?0:1]*k[j<N?0:1]))
  })
  return {n,q,Y}
}

module.exports=function conical({wavelength_nm:w,period_nm:P,angle_deg:a=0,azimuth_deg:phi=0,
  nearfield,incident_n:n=1,substrate_n:ns=1,harmonics:H=4,layers,thickness_nm,fill,ridge_n,groove_n,shift_nm}) {
  check([w,P,n,ns].every(x=>Number.isFinite(x)&&x>0) && Number.isFinite(a) &&
    Math.abs(a)<90 && Number.isFinite(phi),'Require positive lengths, real ports and valid angles')
  check(Number.isInteger(H) && H>=0 && H<=12,'Use 0 to 12 harmonics')
  if (layers!==undefined) check([thickness_nm,fill,ridge_n,groove_n,shift_nm].every(v=>v===undefined),
    'Choose layers or a single profile')
  const profiles=layers===undefined?[{thickness_nm,fill,ridge_n,groove_n,shift_nm}]:layers
  const N=2*H+1, I=eye(2*N)
  check(Array.isArray(profiles) && profiles.length>0 && profiles.length<=32 &&
    profiles.length*N**3<=20000,'Reduce harmonic or layer budget')
  const angle=a*pi/180, az=(phi%360)*pi/180, c=Math.cos(az), s=Math.sin(az)
  const cos=Math.cos(angle), q0=n*cos, sx=n*Math.sin(angle)*c, sy=n*Math.sin(angle)*s
  const step=w/P, K=array(N,i=>[sx+(i-H)*step,sy])
  check((H+1)*step>Math.abs(sx)+Math.sqrt(Math.max(0,Math.max(n,ns)**2-sy*sy))+1e-12,
    'Increase harmonics to include propagating orders')
  const front=exterior(n,K), back=exterior(ns,K)
  const E0=mat(2*N,2,(i,j)=>i%N===H?[(i<N?[cos*c,-s]:[cos*s,c])[j],0]:Z)
  const media=profiles.map(layer=>generator(layer,P,K))
  const rho=Array(profiles.length+1), through=[], doublings=[]
  rho[profiles.length]=product(inverse(sum(I,back.Y)),sum(I,back.Y,-1))
  for (let l=profiles.length-1;l>=0;l--) {
    const layer=profiles[l], d=layer.thickness_nm
    check(Number.isFinite(d)&&d>0,'Require positive thickness_nm')
    const L=slab(media[l],2*pi*d/w)
    doublings[l]=L.count
    const load=rho[l+1]
    through[l]=product(inverse(sum(I,product(L.rb,load),-1)),L.t)
    rho[l]=sum(L.r,product(L.tb,product(load,through[l])))
  }
  const boundary=sum(product(front.Y,sum(I,rho[0])),sum(I,rho[0],-1))
  let f=product(inverse(boundary),product(front.Y,sum(E0,E0)))
  const reflected=sum(product(sum(I,rho[0]),f),E0,-1)
  function flux(l) {
    const b=product(rho[l],f)
    return map(sum(gram(f),gram(b),-1),v=>scale(v,1/q0))
  }
  const starts=[]
  const power=[flux(0)]
  const layer_loss=through.map((T,l)=>{
    if (nearfield!==undefined) starts.push(f)
    f=product(T,f)
    power.push(flux(l+1))
    return sum(power[l],power[l+1],-1)
  })
  const transmitted=product(sum(I,rho.at(-1)),f)
  const R=[0,0], T=[0,0], orders=[]
  K.forEach(([x,y],i)=>{
    const k=Math.hypot(x,y), sign=x*c+y*s<0?-1:1
    const cx=k===0?c:sign*x/k, cy=k===0?s:sign*y/k
    for (const side of ['R','T']) {
      const reflect=side==='R', port=reflect?front:back, q=port.q[i][0]
      if (!q) continue
      const E=reflect?reflected:transmitted, z=(reflect?-q:q)/port.n
      const jones=mat(2,2,(row,j)=>{
        const ex=E[i][j], ey=E[i+N][j]
        const v=row===0?scale(add(scale(ex,cx),scale(ey,cy)),1/z):
          add(scale(ex,-cy),scale(ey,cx))
        return scale(v,Math.sqrt(q/q0))
      })
      const power=array(2,j=>abs2(jones[0][j])+abs2(jones[1][j]))
      const total=reflect?R:T
      power.forEach((v,j)=>total[j]+=v)
      orders.push({m:i-H,side,direction:[x/port.n,y/port.n,z],
        p_axis:[cx*z,cy*z,-(cx*x+cy*y)/port.n],s_axis:[-cy,cx,0],jones,power})
    }
  })
  const layer_absorption=layer_loss.map(L=>[L[0][0][0],L[1][1][0]])
  let residual=eye(2)
  for (const order of orders) residual=sum(residual,gram(order.jones),-1)
  for (const L of layer_loss) residual=sum(residual,L,-1)
  const balance_norm=norm(residual)
  const A=array(2,j=>layer_absorption.reduce((v,row)=>v+row[j],0))
  const balance_error=array(2,j=>1-R[j]-T[j]-A[j])
  check(Number.isFinite(balance_norm) && balance_error.every(Number.isFinite),'Unresolved propagation')
  const local=nearfield===undefined?{}:{nearfield:sample(nearfield,
    {media,starts,rho,profiles,K,P,w,n,cos,layer_loss,I})}
  return {...local,R,T,A,orders,layer_absorption,layer_loss,balance_norm,balance_error,harmonics:H,doublings,
    incident:{direction:[sx/n,sy/n,cos],p_axis:[cos*c,cos*s,-Math.sin(angle)],s_axis:[-s,c,0]},
    warnings:['harmonic_refinement_required']}
}

// Reconstruct a coherent state in SI peak phasors. The optical solve above
// remains unchanged. A separate uniform depth grid permits a volume audit.
function sample(spec,{media,starts,rho,profiles,K,P,w,n,cos,layer_loss,I}) {
  const {source,incident_W_m2:irr,jones=[1,0],probes,
    z_intervals:nz=8,x_intervals:nx=32}=spec??{}
  const N=K.length, Z0=376.730313668
  check(typeof source==='string' && source.trim() && Number.isFinite(irr) && irr>0 &&
    Array.isArray(jones) && jones.length===2,'Require nearfield source, incident_W_m2 and Jones vector')
  const v=jones.map(z=>Number.isFinite(z)?[z,0]:z)
  check(v.every(z=>Array.isArray(z) && z.length===2 && z.every(Number.isFinite)) &&
    Math.abs(v.reduce((s,z)=>s+abs2(z),0)-1)<1e-12,'Use unit incident p,s vector')
  check(Number.isInteger(nz) && nz>=4 && nz%4===0 && nz<=128 &&
    Number.isInteger(nx) && nx>=4 && nx%2===0 && nx<=256 &&
    Array.isArray(probes) && probes.length>0 && probes.length<=64 &&
    profiles.length*(nz+1)*(2*nx+probes.length)<=50000 &&
    profiles.length*nz*N**3<=180000,'Unresolved or excessive nearfield grid')
  for (const {x_nm:x,y_nm:y=0,x_side:side} of probes)
    check(Number.isFinite(x) && Number.isFinite(y) && [undefined,'-','+'].includes(side),
      'Use finite transverse probe coordinates and optional x_side - or +')
  const incident_E_V_m=Math.sqrt(2*Z0*irr/n), k0=2*pi/w
  const drive=v.map(z=>[z])
  const bottom=profiles.reduce((s,l)=>s+l.thickness_nm,0)
  const volume=spec.volume===undefined?null:require('./conicalvolume.cjs')(spec.volume,
    {P,profiles,incident:irr*cos,source,nz})
  let top=0
  const layers=profiles.map(({thickness_nm:d,fill,shift_nm=0,ridge_n,groove_n},l)=>{
    const transfer=volume?.layer(top,d)
    const gen=media[l], shift=shift_nm%P
    const S=slab(gen,k0*d/nz)
    // Backward termination and forward sweep only. Never march a growing
    // evanescent component down the layer to reconstruct a local field.
    const load=[], through=[]
    load[nz]=rho[l+1]
    for (let j=nz-1;j>=0;j--) {
      through[j]=product(inverse(sum(I,product(S.rb,load[j+1]),-1)),S.t)
      load[j]=sum(S.r,product(S.tb,product(load[j+1],through[j])))
    }
    let f=product(starts[l],drive)
    const ridge=epsilon(ridge_n), groove=epsilon(groove_n)
    function region(x,side) {
      if (fill===0 || fill===1) return fill===1
      const u=(x-shift)/P, t=u-Math.round(u)
      if (Math.abs(Math.abs(t)-fill/2)<=1e-12) {
        check(side!==undefined,'Specify x_side at a vertical wall')
        return (t<0)===(side==='+')
      }
      return Math.abs(t)<fill/2
    }
    const resolved=probes.map(({x_nm:x,y_nm:y=0,x_side})=>({x,y,r:region(x,x_side)}))
    const rows=[]
    function plane(j) {
      const b=product(load[j],f), E=sum(f,b), g=sum(f,b,-1)
      const ex=E.slice(0,N), ey=E.slice(N)
      const dx=product(gen.normal,ex)
      const ez=product(gen.longitudinal,K.map(([x,y],i)=>
        [add(scale(g[i][0],-x),scale(g[i+N][0],-y))]))
      const hz=K.map(([x,y],i)=>[add(scale(ey[i][0],x),scale(ex[i][0],-y))])
      function point(x,y,r,full) {
        const e=r?ridge:groove
        const ph=K.map(([a,b])=>{
          const angle=k0*(a*x+b*y)
          check(Math.abs(angle)<1e8,'Transverse phase unresolved')
          return [Math.cos(angle),Math.sin(angle)]
        })
        const series=m=>m.reduce((v,row,i)=>add(v,mul(ph[i],row[0])),Z)
        // Reconstruct the continuous Dx before dividing by local epsilon.
        const electric=[mul(series(dx),reciprocal(e)),series(ey),series(ez)]
        const dissipation=e[1]*electric.reduce((s,z)=>s+abs2(z),0)
        if (!full) return dissipation
        const E_V_m=electric.map(z=>scale(z,incident_E_V_m))
        const magnetic=[scale(series(g.slice(N)),-1),series(g.slice(0,N)),series(hz)]
        const H_A_m=magnetic.map(z=>scale(z,incident_E_V_m/Z0))
        const Ex_series_V_m=scale(series(ex),incident_E_V_m)
        const generation_W_m3=irr*k0*1e9*dissipation/n
        check([...E_V_m.flat(),...H_A_m.flat(),...Ex_series_V_m,generation_W_m3].every(Number.isFinite),
          'Nonfinite local response')
        return {region:r?'ridge':'groove',E_V_m,H_A_m,Ex_series_V_m,generation_W_m3}
      }
      // Composite midpoint over each material separately, with the groove
      // unwrapped into the next period. Both quadratures avoid wall points.
      function lateral(count) {
        let total=0
        for (const [r,start,width] of [[true,-fill/2,fill],[false,fill/2,1-fill]]) {
          if (!width) continue
          for (let m=0;m<count;m++) {
            const x=start+m*width/count
            const value=point(shift+P*(x+.5*width/count),0,r,false)
            total+=value*width/count
            if(transfer&&count===nx) transfer.add(j,shift/P+x,width/count,irr*k0*1e9*value/n)
          }
        }
        return total
      }
      const net=f.reduce((s,[z],i)=>s+abs2(z)-abs2(b[i][0]),0)/(n*cos)
      const fine=lateral(nx)
      rows.push([fine,lateral(nx/2),net*n*cos/k0,fine*(bottom-top-d*j/nz)])
      return {z_nm:top+d*j/nz,net,points:resolved.map(({x,y,r})=>point(x,y,r,true))}
    }
    const planes=array(nz+1,j=>{
      if (j) f=product(through[j-1],f)
      return plane(j)
    })
    transfer?.finish()
    top+=d
    function integrate(channel,stride) {
      let value=0
      for (let j=0;j<=nz;j+=stride)
        value+=rows[j][channel]*(j===0 || j===nz?1:(j/stride)%2?4:2)
      return value*k0*d*stride/(3*nz*n*cos)
    }
    const volume_A=integrate(0,1), horizontal=integrate(1,1), axial=integrate(0,2)
    const flux_A=gramProjection(layer_loss[l],v)
    // Rear-referenced absorption moment by integration by parts:
    // ∫(D-z)(-P') dz = [(z-D)P] - ∫P dz, layer by layer.
    const boundary=(bottom-top+d)*planes[0].net-(bottom-top)*planes[nz].net
    const flux_moment_nm=boundary-integrate(2,1)
    const volume_moment_nm=integrate(3,1)
    const moment={flux_moment_nm,volume_moment_nm,
      difference_nm:volume_moment_nm-flux_moment_nm,
      flux_change_nm:integrate(2,2)-integrate(2,1),
      volume_change_nm:volume_moment_nm-integrate(3,2)}
    check(Object.values(moment).every(Number.isFinite),'Unresolved first moment')
    const load_error=norm(sum(load[0],rho[l],-1))
    check([volume_A,horizontal,axial,flux_A,load_error].every(Number.isFinite),'Unresolved volume audit')
    return {planes,moment,volume_A,flux_A,volume_error:volume_A-flux_A,
      x_change:volume_A-horizontal,z_change:volume_A-axial,load_error}
  })
  // Horizontal tangential matching applies to retained Fourier coefficients.
  // Compare that residual to the one-sided, wall-corrected reconstruction.
  const interfaces=layers.slice(1).map((right,j)=>{
    const left=layers[j].planes.at(-1), next=right.planes[0]
    const gap=(a,b)=>Math.hypot(a[0]-b[0],a[1]-b[1])/incident_E_V_m
    return {z_nm:left.z_nm,points:left.points.map((p,i)=>{
      const q=next.points[i]
      const tangential=Math.max(gap(p.E_V_m[1],q.E_V_m[1]),
        Z0*gap(p.H_A_m[0],q.H_A_m[0]),Z0*gap(p.H_A_m[1],q.H_A_m[1]))
      return {series_jump:Math.max(tangential,gap(p.Ex_series_V_m,q.Ex_series_V_m)),
        reconstructed_jump:Math.max(tangential,gap(p.E_V_m[0],q.E_V_m[0]))}
    })}
  })
  return {source,incident_W_m2:irr,incident_E_V_m,jones:v,probes,interfaces,
    z_intervals:nz,x_intervals:nx,layers,...(volume?{volume:volume.finish(layers)}:{})}
}

function gramProjection(L,v) {
  const y=product(L,v.map(z=>[z]))
  return v.reduce((sum,[a,b],i)=>sum+a*y[i][0][0]+b*y[i][0][1],0)
}
