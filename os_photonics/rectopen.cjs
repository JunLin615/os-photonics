'use strict';

const array=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const positive=x=>Number.isFinite(x) && x>0;
const mag=z=>Math.hypot(...z);
const sub=([x,y],[u,v])=>[x-u,y-v];
const mul=([x,y],[u,v])=>[x*u-y*v,x*v+y*u];
const sinc=x=>Math.abs(x)<1e-6?1-x*x/6:Math.sin(x)/x;

// Interior Gauss nodes remove light-line and symmetry-axis endpoints.
function gauss(n,length) {
  return array(n,j=>{
    let x=Math.cos(Math.PI*(j+0.75)/(n+0.5)),d;
    for (let it=0;it<12;it++) {
      let a=0,b=1;
      for (let i=1;i<=n;i++) [a,b]=[b,((2*i-1)*x*b-(i-1)*a)/i];
      d=n*(x*b-a)/(x*x-1);
      if (Math.abs(b/d)<1e-15) break;
      x-=b/d;
    }
    return [(1+x)*length/2,length/((1-x*x)*d*d)];
  });
}

function solve(A,rhs) {
  const n=A.length;
  const M=A.map((row,i)=>row.concat([rhs[i]]));
  for (let j=0;j<n;j++) {
    let p=j;
    for (let i=j+1;i<n;i++) if (mag(M[i][j])>mag(M[p][j])) p=i;
    [M[p],M[j]]=[M[j],M[p]];
    const [x,y]=M[j][j],v=x*x+y*y;
    if (!(v>1e-22)) throw new RangeError('ill-conditioned aperture solve');
    for (let k=j;k<=n;k++) M[j][k]=mul(M[j][k],[x/v,-y/v]);
    for (let i=0;i<n;i++) if (i!==j) {
      const c=M[i][j];
      for (let k=j;k<=n;k++) M[i][k]=sub(M[i][k],mul(c,M[j][k]));
    }
  }
  const field=M.map(row=>row[n]);
  const residual=Math.max(...A.map((row,i)=>mag(row.reduce((r,z,j)=>
    sub(r,mul(z,field[j])),rhs[i]))));
  return {field,residual};
}

// Work in local coordinates with Ey even-even. Lengths in vacuum wavelengths.
// Each TE or TM transverse electric pattern has unit mean square in the box.
function basis(w,h,g,L) {
  const terms=[];
  const bulk=typeof g==='number'?g:0;
  for (let m=1;m<=L;m+=2) for (let n=0;n<=L;n+=2) {
    const a=m/(2*w),b=n/(2*h),u=Math.hypot(a,b),s=bulk*bulk-u*u;
    if (bulk && Math.abs(s)<1e-9*bulk*bulk) throw new RangeError('retained guide mode at cutoff');
    const q=Math.sqrt(Math.abs(s));
    terms.push({m,n,type:'TE',X:-b/u,Y:a/u,y:s>0?[q,0]:[0,q]});
    if (n) terms.push({m,n,type:'TM',X:a/u,Y:b/u,y:s>0?[bulk*bulk/q,0]:[0,-bulk*bulk/q]});
  }
  return terms;
}

// Exact normalized Fourier transforms. In a centered opening,
// cos(m pi x/w) sin(n pi y/h) is odd-odd and sin cos is even-even.
function spectrum(terms,w,h,q,u,v,P,S) {
  const x=Math.PI*w*q*u,y=Math.PI*h*q*v;
  for (let j=0;j<terms.length;j++) {
    const {m,n,X,Y}=terms[j];
    const a=m*Math.PI/2,b=n*Math.PI/2;
    const xp=sinc(x+a),xm=sinc(x-a),yp=sinc(y+b),ym=sinc(y-b);
    const f=((m+n)%4===1?1:-1)*(n?2:Math.SQRT2)/4;
    const ex=f*X*(xp-xm)*(yp-ym),ey=f*Y*(xp+xm)*(yp+ym);
    P[j]=u*ex+v*ey;
    S[j]=u*ey-v*ex;
  }
}

// Spatial cross-correlation of two box factors at a positive shift.
// Both sit in the same reflection sector, so the correlation is even.
function corr(m,p,x,sine) {
  const length=1-x;
  function integral(k) {
    const t=k*Math.PI*length/2;
    return sinc(t)*Math.cos(t+m*Math.PI*x);
  }
  return Math.sqrt((m?2:1)*(p?2:1))*length*
    (integral(m-p)+(sine?-1:1)*integral(m+p))/2;
}

// Independent physical-space dyadic Green reaction. Move the derivatives
// onto transverse curls of the aperture patterns (zero tangential rim).
// Two Duffy triangles cancel the 1/r singularity with the Jacobian.
function spatial(A,terms,w,h,n,order) {
  const nodes=gauss(order,1);
  const curl=terms.map(v=>v.m*v.Y/(2*w)-v.n*v.X/(2*h));
  for (const [t,dt] of nodes) for (const [u,du] of nodes)
    for (const [x,y] of [[t,t*u],[t*u,t]]) {
      const r=Math.hypot(w*x,h*y),phase=2*Math.PI*n*r;
      const f=4*w*h*dt*du*t/r,s=f*Math.sin(phase),c=-f*Math.cos(phase);
      for (let i=0;i<terms.length;i++) for (let j=0;j<=i;j++) {
        const a=terms[i],b=terms[j];
        const cx=corr(a.m,b.m,x,false),cy=corr(a.n,b.n,y,false);
        const ex=a.X*b.X*cx*corr(a.n,b.n,y,true);
        const ey=a.Y*b.Y*cy*corr(a.m,b.m,x,true);
        const v=n*n*(ex+ey)-curl[i]*curl[j]*cx*cy;
        A[i][j][0]+=v*s;
        A[i][j][1]+=v*c;
      }
    }
  for (let i=0;i<A.length;i++) for (let j=0;j<i;j++) A[j][i]=A[i][j].slice();
}

function analyze(w,h,g,n,L,tail,order,capture) {
  const terms=basis(w,h,g,L),N=terms.length;
  const P=new Float64Array(N),S=new Float64Array(N);
  const A=terms.map(()=>terms.map(()=>[0,0]));
  const hybrid=typeof g==='object',Y=hybrid?1:terms[0].y[0];
  const area=4*w*h;
  const samples=gauss(order,1);
  // q is transverse wavenumber/k0, t is real or imaginary axial
  // wavenumber magnitude/k0. q dq = +/- t dt cancels the TM singularity.
  if (tail===null) spatial(A,terms,w,h,n,order);
  else for (let part=0;part<2;part++) {
    const span=part?tail:n,panels=Math.ceil(span*Math.max(w,h,1));
    for (let p=0;p<panels;p++) {
      const k=Math.ceil(order*2+3*(p+1)*span/panels*Math.max(w,h));
      const angles=gauss(k,Math.PI/2);
      for (const [s,ds] of samples) {
        const t=(s+p)*span/panels,q=Math.sqrt(n*n+(part?1:-1)*t*t);
        for (const [a,da] of angles) {
          spectrum(terms,w,h,q,Math.cos(a),Math.sin(a),P,S);
          const weight=area*da*ds*span/panels;
          for (let i=0;i<N;i++) for (let j=0;j<N;j++)
            A[i][j][part]+=weight*((part?-1:1)*n*n*P[i]*P[j]+t*t*S[i]*S[j]);
        }
      }
    }
  }
  let field,residual,R,report;
  if (hybrid) {
    const result=require('./rectfacet.cjs').aperture(w,h,g,L,terms,A,capture);
    ({field,residual,R}=result);
    const {field:trace,...summary}=result;
    report={...summary,trace};
  } else {
    const load=A[0][0].slice();
    terms.forEach(({y},i)=>{A[i][i][0]+=y[0]; A[i][i][1]+=y[1];});
    ({field,residual}=solve(A,terms.map((_,i)=>[i?0:2*Y,0])));
    const modes=terms.map(({m,n,type,y},i)=>{
      const r=sub(field[i],[Number(!i),0]);
      return {m,n,type,admittance:y,r,reflected_W:y[0]/Y*mag(r)**2};
    });
    R=modes.reduce((s,m)=>s+m.reflected_W,0);
    report={modes,load,prescribed_W:load[0]/Y,r:modes[0].r};
  }

  // Integrate the actual outgoing far field on another angular grid.
  let radial_W=0,azimuthal_W=0;
  const angles=gauss(order*3+1,Math.PI/2);
  for (const [c,dc] of gauss(order*2+1,1)) for (const [a,da] of angles) {
    spectrum(terms,w,h,n*Math.sqrt(1-c*c),Math.cos(a),Math.sin(a),P,S);
    const weight=area*n**3*da*dc/Y;
    let x=0,y=0,z=0,t=0;
    for (let i=0;i<N;i++) {
      x+=P[i]*field[i][0];y+=P[i]*field[i][1];
      z+=S[i]*field[i][0];t+=S[i]*field[i][1];
    }
    radial_W+=weight*(x*x+y*y);
    azimuthal_W+=weight*c*c*(z*z+t*t);
  }
  const radiated_W=radial_W+azimuthal_W,balance_error_W=1-R-radiated_W;
  if (!(Math.abs(balance_error_W)<1e-6 && residual/Y<1e-9))
    throw new RangeError('unresolved far field or aperture residual');
  return {harmonics:L,tail,order,...report,
    R,radial_W,azimuthal_W,radiated_W,balance_error_W,residual};
}

// Contract a reciprocal incoming solid-angle power wave with the
// actual outgoing solution. A pixel is constant in transported x/y.
function receive(w,h,g,n,swap,solution,{na,inner_na=0,azimuth_rad,ex,ey,offset_nm,rotation_rad,uncertainty},order,wavelength_nm,source) {
  const R=ex?.length,M=ex?.[0]?.length
  const valid=a=>Array.isArray(a)&&a.length===R&&a.every(row=>Array.isArray(row)&&row.length===M&&
    row.every(z=>Array.isArray(z)&&z.length===2&&z.every(Number.isFinite)))
  if(!(positive(na)&&na<=n&&R>=1&&M>=4&&R*M<=2048&&valid(ex)&&valid(ey)))
    throw Error('Expected NA and rectangular complex x/y angular amplitudes')
  if (!(Number.isFinite(inner_na)&&inner_na>=0&&inner_na<na) ||
      (azimuth_rad!==undefined && !(Array.isArray(azimuth_rad)&&azimuth_rad.length===2&&
        azimuth_rad.every(Number.isFinite)&&Math.abs(azimuth_rad[0])<=2*Math.PI&&
        azimuth_rad[1]>azimuth_rad[0]&&azimuth_rad[1]-azimuth_rad[0]<=2*Math.PI)))
    throw Error('Expected 0 <= inner_na < na and positive azimuth interval up to one turn')
  const align=offset_nm!==undefined || rotation_rad!==undefined
  const shift=offset_nm===undefined?[0,0,0]:offset_nm
  const theta=rotation_rad===undefined?0:rotation_rad
  if (!Array.isArray(shift)||shift.length!==3||!shift.every(Number.isFinite)||!Number.isFinite(theta))
    throw new RangeError('Expected finite [dx,dy,dz] nm and polarization rotation in radians')
  const ct=Math.cos(theta),st=Math.sin(theta),k=2*Math.PI*n/wavelength_nm
  if (uncertainty!==undefined && ![uncertainty?.phase_rad,uncertainty?.rotation_rad]
      .every(x=>Number.isFinite(x)&&x>=0&&x<=Math.PI))
    throw new RangeError('Need phase_rad and rotation_rad error bounds in [0,pi]')
  const terms=basis(w,h,g,solution.harmonics)
  const field=solution.trace??solution.modes.map(({r},i)=>[r[0]+Number(!i),r[1]])
  const factor=Math.sqrt(w*h*n**3/(solution.trace?1:terms[0].y[0]))
  const top=Math.sqrt((1-inner_na/n)*(1+inner_na/n))
  const bottom=Math.sqrt((1-na/n)*(1+na/n))
  const dc=((na-inner_na)/n)*((na+inner_na)/n)/((top+bottom)*R)
  const dp=azimuth_rad?(azimuth_rad[1]-azimuth_rad[0])/M:2*Math.PI/M
  const start=azimuth_rad?azimuth_rad[0]:-dp/2
  const nodes=gauss(order,1),P=[],S=[]
  const accum=(v,x,a)=>{v[0]+=x[0]*a;v[1]+=x[1]*a}
  // Phase swing bound for any two points of one angular cell.
  const span=k*(Math.hypot(shift[0],shift[1])*(Math.sqrt(2*dc)+dp*na/n)+Math.abs(shift[2])*dc)
  if (!Number.isFinite(span)) throw new RangeError('Unresolved phase scale')
  const total=[0,0],perpendicular=[0,0],dA=array(3,()=>[0,0])
  let phaseSum=0,rotationSum=0
  let power=0,limit=0,cone=0,xx=0,yy=0,xy=0,spin=0,radial=0,azimuthal=0
  const cells=array(R,i=>array(M,j=>{
    const x=[0,0],y=[0,0]
    for(const [a,wa] of nodes)for(const [b,wb] of nodes) {
      // Smooth the square root at the pole for off-axis phase gradients.
      const pole=align && i===0 && inner_na===0
      const c=top-dc*(i+(pole?a*a:a)),phi=start+dp*(j+b),u=Math.cos(phi),v=Math.sin(phi)
      spectrum(terms,w,h,n*Math.sqrt(1-c*c),swap?v:u,swap?u:v,P,S)
      const p=[0,0],s=[0,0]
      for(let l=0;l<terms.length;l++) {
        accum(p,field[l],factor*P[l])
        accum(s,field[l],factor*S[l]*c*(swap?-1:1))
      }
      const weight=wa*wb*(pole?2*a:1)
      const dw=weight*dc*dp
      if (source) {
        // Project the incident pupil directly onto the aperture test
        // functions before solving the guide. Retain the incoming phase.
        const x=ex[i][j],y=ey[i][j],sin=Math.sqrt(1-c*c)
        const ph=k*(sin*(u*shift[0]+v*shift[1])+c*shift[2])
        const z=[Math.cos(ph),Math.sin(ph)]
        const U=mul(z,x.map((a,l)=>ct*a-st*y[l]))
        const V=mul(z,y.map((a,l)=>ct*a+st*x[l]))
        for (let l=0;l<terms.length;l++) {
          const s=S[l]*c*(swap?-1:1)
          accum(source[l],U,dw*factor*(u*P[l]-v*s))
          accum(source[l],V,dw*factor*(v*P[l]+u*s))
        }
      }
      const X=[u*p[0]-v*s[0],u*p[1]-v*s[1]],Y=[v*p[0]+u*s[0],v*p[1]+u*s[1]]
      radial+=dw*mag(p)**2
      azimuthal+=dw*mag(s)**2
      xx+=dw*mag(X)**2
      yy+=dw*mag(Y)**2
      xy+=dw*(X[0]*Y[0]+X[1]*Y[1])
      spin+=dw*(X[0]*Y[1]-X[1]*Y[0])
      if (align) {
        // Transpose the real Jones rotation onto the reciprocal kernel.
        // Translating an incoming exp(-i k d.r) field by D adds +k d.D.
        const sin=Math.sqrt(1-c*c),q=[k*sin*u,k*sin*v,k*c]
        const phase=q[0]*shift[0]+q[1]*shift[1]+q[2]*shift[2]
        const z=[Math.cos(phase),Math.sin(phase)]
        const U=mul(z,X.map((a,l)=>ct*a+st*Y[l]))
        const V=mul(z,Y.map((a,l)=>ct*a-st*X[l]))
        accum(x,U,weight)
        accum(y,V,weight)
        const value=mul(U,ex[i][j])
        accum(value,mul(V,ey[i][j]),1)
        for (let l=0;l<3;l++) accum(dA[l],[-value[1],value[0]],dw*q[l])
      } else {
        accum(x,X,weight)
        accum(y,Y,weight)
      }
    }
    power+=dc*dp*(mag(ex[i][j])**2+mag(ey[i][j])**2)
    limit+=dc*dp*(mag(x)**2+mag(y)**2)
    const a=mul(x,ex[i][j])
    accum(a,mul(y,ey[i][j]),1)
    accum(total,a,dc*dp)
    accum(perpendicular,mul(y,ex[i][j]),dc*dp)
    accum(perpendicular,mul(x,ey[i][j]),-dc*dp)
    if (uncertainty) rotationSum+=dc*dp*mag(sub(mul(y,ex[i][j]),mul(x,ey[i][j])))
    const size=mag(a)
    phaseSum+=size*dc*dp
    return [x,y,size?[a[0]/size,-a[1]/size]:[1,0]]
  }))
  cone=radial+azimuthal
  const eta=mag(total)**2/power
  if(!(positive(power)&&positive(limit)&&eta<=limit+1e-9&&limit<=cone+1e-9&&cone<=1+1e-6))
    throw Error('Unresolved angular projection')
  const matched=k=>cells.map(row=>row.map(v=>[v[k][0]/Math.sqrt(limit),-v[k][1]/Math.sqrt(limit)]))
  const aperture={na,...(inner_na?{inner_na}:{}),...(azimuth_rad?{azimuth_rad}:{}),
    ...(align?{offset_nm:shift,rotation_rad:theta}:{})}
  let alignment
  if (align) {
    const cross=2*(total[0]*perpendicular[0]+total[1]*perpendicular[1])/power
    const ortho=mag(perpendicular)**2/power
    const gap=Math.hypot(eta-ortho,cross)
    const correction=gap>1e-13*limit?Math.atan2(cross,eta-ortho)/2:null
    const corrected=g=>cells.map((row,i)=>row.map((v,j)=>mul(v[2],g[i][j])))
    alignment={phase_span_bound_rad:span,phase_sampling_warning:span>2*Math.PI,
      amplitude_gradient_per_nm:dA,eta_gradient_per_nm:dA.map(([x,y])=>2*(x*total[0]+y*total[1])/power),
      rotation_delta_rad:correction,rotation_eta:(eta+ortho+gap)/2,rotation_contrast:gap,
      phase_only_eta:phaseSum**2/power,
      phase_only:{...aperture,ex:corrected(ex),ey:corrected(ey)}}
  }
  let sensitivity
  if (uncertainty) {
    // Triangle bound per pixel on exp(i p)(A cos q+B sin q) - A.
    const {phase_rad:p,rotation_rad:q}=uncertainty
    const radius=(2*Math.sin(p/2)+1-Math.cos(q))*phaseSum+
      Math.sin(Math.min(q,Math.PI/2))*rotationSum
    const center=mag(total)
    sensitivity={...uncertainty,amplitude_radius_sqrt_W:radius,
      eta_interval:[Math.max(0,center-radius)**2/power,Math.min(limit,(center+radius)**2/power)],
      phase_error_rad:center>radius?Math.asin(radius/center):null}
  }
  return {...(align?{alignment}:{}),...(uncertainty?{sensitivity}:{}),incident_W:power,guided_W:mag(total)**2,eta,pixel_limit:limit,cone_limit:cone,
    amplitude_sqrt_W:total,solid_angle_sr:dc*dp*R*M,
    collected:{radial_W:radial,azimuthal_W:azimuthal,x_W:xx,y_W:yy,
      stokes_W:[xx+yy,xx-yy,2*xy,2*spin]},
    matched:{...aperture,ex:matched(0),ey:matched(1)}}
}

module.exports=function rectopen(input) {
  const {wavelength_nm,box_nm,n_guide:bulk,guide,n_exterior:n,polarization,harmonics:L=3,tail:T=12}=input;
  const hybrid=guide!==undefined,peak=hybrid?guide?.n_core:bulk;
  if (![wavelength_nm,peak,n].every(positive) || !Array.isArray(box_nm) || box_nm.length!==2 ||
      !box_nm.every(positive) || !['Ex','Ey'].includes(polarization) ||
      !Number.isInteger(L) || L<2 || L>5 || !Number.isInteger(T) || T<6 || T>32)
    throw new RangeError('need nm dimensions, indices, Ex or Ey, harmonics 2..5, tail 6..32');
  const [w,h]=(polarization==='Ex'?box_nm.slice().reverse():box_nm).map(x=>x/wavelength_nm);
  if (hybrid && (bulk!==undefined || !positive(guide.n_clad) || peak<guide.n_clad ||
      !Array.isArray(guide.core_nm) || guide.core_nm.length!==2 ||
      !guide.core_nm.every((v,i)=>positive(v)&&v<box_nm[i])))
    throw new RangeError('give either n_guide or a lossless centered guide inside the box')
  const g=hybrid?{swap:polarization==='Ex',n_core:peak,n_clad:guide.n_clad,core_nm:
    (polarization==='Ex'?guide.core_nm.slice().reverse():guide.core_nm).map(x=>x/wavelength_nm)}:bulk
  if (!(2*w*peak>1 && Math.max(w,h)*Math.max(n,peak)<=2 && Math.max(w,h)<=2 && n<=3))
    throw new RangeError('below cutoff or too large for small aperture quadrature');
  if (Math.max(w/h,h/w)>8) throw new RangeError('aspect ratio above 8');
  const instrument=input.instrument
  let port
  if (instrument!==undefined) {
    const q=instrument?.guide
    if (!hybrid || !input.receive || !Number.isFinite(instrument?.length_nm) || instrument.length_nm<0 ||
        !positive(q?.n_clad) || !positive(q?.n_core) || q.n_core<q.n_clad ||
        Math.max(w,h)*q.n_core>2 || !Array.isArray(q.core_nm) || q.core_nm.length!==2 ||
        !q.core_nm.every((x,i)=>positive(x)&&x<box_nm[i]))
      throw new RangeError('instrument requires guide, receive and a nonnegative length_nm with instrument.guide')
    port={n_core:q.n_core,n_clad:q.n_clad,swap:g.swap,
      core_nm:(g.swap?q.core_nm.slice().reverse():q.core_nm).map(x=>x/wavelength_nm)}
  }
  let fineSolve,baseSolve
  const fine=analyze(w,h,g,n,L,T*2,10,port && (f=>{fineSolve=f}));
  function change(v) {
    return {harmonics:v.harmonics,tail:v.tail,order:v.order,load:v.load,r:v.r,R:v.R,
      r_error:mag(sub(fine.r,v.r)),delta_R:fine.R-v.R};
  }
  const base=analyze(w,h,g,n,L-1,T*2,10,port && (f=>{baseSolve=f}))
  let receive_mode,roundtrip
  if(input.receive!==undefined) {
    const calc=k=>receive(w,h,g,n,polarization==='Ex',fine,input.receive,k,wavelength_nm)
    const a=calc(3),b=calc(6)
    const low=receive(w,h,g,n,polarization==='Ex',base,input.receive,6,wavelength_nm)
    if (port) {
      const run=(solution,solve)=>{
        const source=array(solution.trace.length,()=>[0,0])
        receive(w,h,g,n,g.swap,solution,input.receive,8,wavelength_nm,source)
        const result=solve(port,instrument.length_nm/wavelength_nm,source)
        const reciprocal=receive(w,h,g,n,g.swap,{...solution,trace:result.trace},
          input.receive,6,wavelength_nm)
        const error=mag(sub(result.full.amplitude_sqrt_W,reciprocal.amplitude_sqrt_W))
        const eta=result.full.guided_W/b.incident_W
        if (!(Number.isFinite(error)&&eta<=1+1e-6))
          throw new RangeError('unresolved receiver power')
        return {...result,eta,reciprocal_amplitude_sqrt_W:reciprocal.amplitude_sqrt_W,
          reciprocity_error_normalized:error/Math.sqrt(b.incident_W),
          sensitivity:reciprocal.sensitivity,phase_sampling_warning:reciprocal.alignment?.phase_sampling_warning}
      }
      const closed=run(fine,fineSolve),lower=run(base,baseSolve)
      roundtrip={...closed,reference_plane_nm:-instrument.length_nm,instrument,
        basis_delta_eta:closed.eta-lower.eta,basis_n_eff:lower.port.n_eff,
        basis_delta_sqrt_W:sub(closed.full.amplitude_sqrt_W,lower.full.amplitude_sqrt_W)}
    }
    if (b.alignment) {
      b.alignment.delta_gradient_per_nm=b.alignment.eta_gradient_per_nm.map((x,i)=>
        x-a.alignment.eta_gradient_per_nm[i])
      b.alignment.delta_phase_only_eta=b.alignment.phase_only_eta-a.alignment.phase_only_eta
      b.alignment.delta_rotation_eta=b.alignment.rotation_eta-a.alignment.rotation_eta
      b.alignment.basis_delta_phase_only_eta=b.alignment.phase_only_eta-low.alignment.phase_only_eta
    }
    const diff=q=>b.collected.stokes_W.map((x,i)=>x-q.collected.stokes_W[i])
    receive_mode={...b,
      angular_amplitude_delta_sqrt_W:sub(b.amplitude_sqrt_W,a.amplitude_sqrt_W),
      basis_amplitude_delta_sqrt_W:sub(b.amplitude_sqrt_W,low.amplitude_sqrt_W),delta_eta:b.eta-a.eta,delta_limit:b.pixel_limit-a.pixel_limit,
      delta_cone:b.cone_limit-a.cone_limit,delta_stokes_W:diff(a),
      basis_delta_eta:b.eta-low.eta,basis_delta_cone:b.cone_limit-low.cone_limit,
      basis_delta_stokes_W:diff(low)}
  }
  return {...(roundtrip?{roundtrip}:{}),...(receive_mode?{receive_mode}:{}),method:'flanged-rectangular-PEC',wavelength_nm,box_nm,...(hybrid?{guide}:{n_guide:g}),n_exterior:n,
    polarization,reference_plane_nm:0,incident_W:1,fine,
    green:change(analyze(w,h,g,n,L,null,28)),
    basis:change(base),
    spectral:change(analyze(w,h,g,n,L,T,10)),
    quadrature:change(analyze(w,h,g,n,L,T*2,7))};
};
