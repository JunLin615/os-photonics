'use strict';
const {sector}=require('./rectvector.cjs');
const focus=require('./focus.cjs');
const Z0=376.730313668;
const tau=2*Math.PI;
const positive=x=>Number.isFinite(x) && x>0;
const array=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const sq=([a,b])=>a*a+b*b;
const sinc=x=>Math.abs(x)<1e-6?1-x*x/6:Math.sin(x)/x;

// Centered integral of one normalized box harmonic over width D.
// Even factors are real, odd factors represented by their imaginary part.
function transform(j,sine,L,D,q) {
  const a=j*Math.PI/L;
  const p=sinc((q-a)*D/2),m=sinc((q+a)*D/2);
  const sign=j%4<2?1:-1;
  const scale=(j?Math.SQRT2:1)*sign*D/2;
  if (sine) return j%2?scale*(p+m):scale*(m-p);
  return j%2?scale*(p-m):scale*(p+m);
}

function aperture(input,limit) {
  const {box_nm:[w,h],core_nm:[x,y],wavelength_nm,n_core,n_clad,polarization}=input;
  const mode=sector({wavelength_nm,n_core,n_clad,spacing_nm:1,core_cells:[x,y],
    padding_cells:[(w-x)/2,(h-y)/2]},limit,polarization,0);
  if (mode.status!=='propagating') throw new RangeError('no resolved incident mode');
  const b=mode.n_eff;
  const terms=mode.H_series_A_m.map(({m,n,A,B,C})=>({m,n,
    ex:Z0*(b*B+n*wavelength_nm*C/(2*h)),
    ey:-Z0*(b*A+m*wavelength_nm*C/(2*w))}));
  const spectrum=(qx,qy)=>{
    let X=0,Y=0;
    // Equal transverse parity means each product is real. A pair
    // of odd transforms contributes a minus sign from i squared.
    for (const [D,E,f] of [[w,h,1/n_clad**2],[x,y,1/n_core**2-1/n_clad**2]]) {
      if (!f) continue;
      for (const {m,n,ex,ey} of terms) {
        const sign=m%2?-1:1;
        X+=sign*f*ex*transform(m,false,w,D,qx)*transform(n,true,h,E,qy);
        Y-=sign*f*ey*transform(m,true,w,D,qx)*transform(n,false,h,E,qy);
      }
    }
    return [X*1e-18,Y*1e-18];
  };
  return {spectrum,n_eff:b,above_cladding:mode.above_cladding,power_W:mode.power_W};
}

function integrate(input,ap,sub,save) {
  const {wavelength_nm,focus:{n=1,na,focal_length_nm:f,ex,ey}}=input;
  const R=ex.length,M=ex[0].length,k=tau*n/wavelength_nm;
  const c0=Math.sqrt((1-na/n)*(1+na/n)),dc=(na/n)**2/((1+c0)*R),dp=tau/M;
  const weight=n/(2*Z0),F=f*1e-9;
  const cells=array(R,()=>array(M,()=>[0,0]));
  let collected=0,outside=0,radial=0,azimuthal=0;
  // Outgoing direction (s u,s v,-c) reverses the incident focus ray.
  // Combine both obliquity and angular Jacobian in the flux amplitudes.
  function band(start,step,inside) {
    const dw=step*dp/(sub*sub);
    if (!dw) return;
    for (let i=0;i<R*sub;i++) {
      const c=start-step*(i+0.5)/sub,s=Math.sqrt((1-c)*(1+c));
      for (let j=0;j<M*sub;j++) {
        const phi=((j+0.5)/sub-0.5)*dp,u=Math.cos(phi),v=Math.sin(phi);
        const [X,Y]=ap.spectrum(k*s*u,k*s*v);
        const P=k*1e9/tau*(u*X+v*Y),S=k*1e9/tau*c*(u*Y-v*X);
        const power=weight*dw*(P*P+S*S);
        if (!inside) {outside+=power;continue;}
        collected+=power;
        radial+=weight*dw*P*P;
        azimuthal+=weight*dw*S*S;
        const cell=cells[Math.floor(i/sub)][Math.floor(j/sub)];
        const a=weight*F*Math.sqrt(c)*dw;
        cell[0]+=a*(u*P-v*S);
        cell[1]+=a*(v*P+u*S);
      }
    }
  }
  band(1,dc,true);
  band(c0,c0/R,false);
  let re=0,im=0,pupil=0,best=0;
  for (let i=0;i<R;i++) {
    const g=weight*F*F*dc*dp*(1-(i+0.5)*dc);
    for (let j=0;j<M;j++) {
      pupil+=g*(sq(ex[i][j])+sq(ey[i][j]));
      // Reciprocal bilinear product with the -i Debye phase.
      const a=cells[i][j];
      re+=a[0]*ex[i][j][1]+a[1]*ey[i][j][1];
      im-=a[0]*ex[i][j][0]+a[1]*ey[i][j][0];
      best+=sq(a)/g;
      cells[i][j]=a.map(x=>x/g);
    }
  }
  const total=collected+outside;
  if (![total,collected,pupil,best].every(positive)) throw new RangeError('unresolved power or pupil');
  const overlap=[re,im].map(x=>x/Math.sqrt(total*pupil));
  const eta=sq(overlap);
  if (!(eta<=best/total+1e-10 && best<=collected*(1+1e-10)))
    throw new RangeError('inconsistent angular power');
  const result={subdivision:sub,radiated_W:total,collected_W:collected,
    radial_W:radial,azimuthal_W:azimuthal,pupil_W:pupil,
    collection_limit:collected/total,pixel_limit:best/total,overlap,eta};
  if (save) {
    const field=l=>cells.map(row=>row.map(v=>[0,v[l]/Math.sqrt(best)]));
    result.matched_focus={n,na,focal_length_nm:f,ex:field(0),ey:field(1)};
  }
  return result;
}

module.exports=function rectpupil(input) {
  const {wavelength_nm,box_nm,core_nm,n_core,n_clad,polarization,harmonics:H=3,focus:p}=input;
  const pair=a=>Array.isArray(a) && a.length===2 && a.every(positive);
  const rays=p?.ex?.length*p?.ex?.[0]?.length;
  if (!positive(wavelength_nm) || !pair(box_nm) || !pair(core_nm) ||
      !core_nm.every((x,i)=>x<box_nm[i]) || !positive(n_clad) || !positive(n_core) || n_core<n_clad ||
      !['Ex','Ey'].includes(polarization) || !Number.isInteger(H) || H<2 || H>5 ||
      !(rays>=1 && rays<=2048) || p.points_nm!==undefined || p.wavelength_nm!==undefined)
    throw new RangeError('need nm box and centered core, Ex or Ey, order 2..5 and focus pupil only');
  const check=focus({...p,wavelength_nm,points_nm:[[0,0,0]]});
  if (!positive(check.pupil_power_w)) throw new RangeError('empty pupil power');
  const base=aperture(input,H),fine=aperture(input,2*H);
  const coarse=integrate(input,fine,1,false),middle=integrate(input,fine,2,false);
  const result=integrate(input,fine,4,true),low=integrate(input,base,4,false);
  const plate=input.stack===undefined?{}:{plate:require('./crystalmatch.cjs')(input,result)}
  return {...plate,method:'prescribed-rectangular-aperture',wavelength_nm,box_nm,core_nm,n_core,n_clad,
    polarization,harmonics:H,n_eff:fine.n_eff,above_cladding:fine.above_cladding,
    incident_mode_W:fine.power_W,pupil_grid:[p.ex.length,p.ex[0].length],
    coarse,middle,low_order:low,fine:result,
    angular_delta_eta:result.eta-middle.eta,basis_delta_eta:result.eta-low.eta,
    angular_delta_W:result.radiated_W-middle.radiated_W,basis_delta_W:result.radiated_W-low.radiated_W};
};
