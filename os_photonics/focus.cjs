'use strict';

const tau=2*Math.PI;
const Z0=376.730313; // vacuum impedance, ohm
const positive=x=>Number.isFinite(x) && x>0;
const zeros=()=>[[0,0],[0,0],[0,0]];
const length2=([a,b])=>a*a+b*b;
const dot=([a,b],[c,d])=>a*c+b*d;
const cross=(a,b)=>[0,1,2].map(i=>{
  const j=(i+1)%3, k=(i+2)%3;
  return a[j]*b[k]-a[k]*b[j];
});

function validate(rows,h,w) {
  if (!Array.isArray(rows) || rows.length!==h) throw Error('invalid pupil rings');
  for (const row of rows) {
    if (!Array.isArray(row) || row.length!==w) throw Error('invalid azimuth count');
    for (const p of row) {
      if (!Array.isArray(p) || p.length!==2 || !Number.isFinite(p[0]) || !Number.isFinite(p[1]))
        throw Error('pupil samples must be finite complex pairs');
    }
  }
}

function addRay(field,ray,re,im) {
  for (let j=0;j<3;j++) {
    const [a,b]=ray[j];
    field[j][0]+=a*re-b*im;
    field[j][1]+=a*im+b*re;
  }
}

// Peak phasors, so time-averaged energy flux is Re(E x H*)/2.
function poynting(e,h) {
  return [0,1,2].map(i=>{
    const j=(i+1)%3, k=(i+2)%3;
    return (dot(e[j],h[k])-dot(e[k],h[j]))/2;
  });
}

module.exports = function focus({wavelength_nm,n=1,na,focal_length_nm:f,ex,ey,points_nm}) {
  if (![wavelength_nm,n,na,f].every(positive) || na>n)
    throw Error('positive wavelength, index, focal length and 0 < na <= n required');
  const rings=ex?.length, count=ex?.[0]?.length;
  if (!(rings>=1 && count>=1)) throw Error('empty pupil');
  validate(ex,rings,count);
  validate(ey,rings,count);
  if (!Array.isArray(points_nm) || !points_nm.length) throw Error('expected focus points');

  const k=tau*n/wavelength_nm;
  const sinMax=na/n, cosMin=Math.sqrt((1-sinMax)*(1+sinMax));
  // Rationalized 1-cos(theta_max) for small apertures.
  const dc=sinMax*sinMax/((1+cosMin)*rings), dphi=tau/count;
  const factor=k*f*dc/count;
  if (![dc,k,factor].every(positive)) throw Error('unresolved quadrature scales');
  const rays=[];
  let power=0, last=0;
  for (let i=0;i<rings;i++) {
    const gap=(i+0.5)*dc, c=1-gap, s=Math.sqrt(gap*(2-gap));
    for (let j=0;j<count;j++) {
      const u=Math.cos(j*dphi), v=Math.sin(j*dphi);
      const dir=[-s*u,-s*v,c];
      const x=ex[i][j], y=ey[i][j];
      const e=zeros(), h=zeros();
      // Rotate the radial polarization into the ray meridian, leaving
      // the azimuthal component fixed. The pupil coordinates are +u,+v.
      for (let m=0;m<2;m++) {
        const radial=u*x[m]+v*y[m];
        const vector=[x[m]-gap*u*radial,y[m]-gap*v*radial,s*radial];
        const magnetic=cross(dir,vector);
        for (let l=0;l<3;l++) {
          e[l][m]=vector[l];
          h[l][m]=magnetic[l]*n/Z0;
        }
      }
      rays.push({dir,e,h,weight:factor*Math.sqrt(c)});
      // Sine condition: pupil area element f^2 cos(theta) dOmega.
      const p=(length2(x)+length2(y))*c;
      power+=p;
      if (i===rings-1) last+=p;
    }
  }

  const pupil_power_w=n/(2*Z0)*(f*1e-9)**2*dc*dphi*power;
  const ringWidth=2*Math.asin(Math.sqrt(dc/2));
  let maxPhase=0;
  const samples=points_nm.map(point=>{
    if (!Array.isArray(point) || point.length!==3 || !point.every(Number.isFinite))
      throw Error('expected finite [x,y,z] points in nm');
    const [x,y,z]=point;
    const e=zeros(), h=zeros();
    for (const {dir,e:er,h:hr,weight} of rays) {
      const phase=k*(dir[0]*x+dir[1]*y+dir[2]*z);
      // -i k f/(2 pi) sqrt(cos theta) exp(i k dir.r) dOmega
      const re=weight*Math.sin(phase), im=-weight*Math.cos(phase);
      addRay(e,er,re,im);
      addRay(h,hr,re,im);
    }
    const flux=poynting(e,h);
    if (![...e.flat(),...h.flat(),...flux].every(Number.isFinite))
      throw Error('unresolved focal field');
    maxPhase=Math.max(maxPhase,k*Math.hypot(x,y,z)*ringWidth,
      k*Math.hypot(x,y)*sinMax*dphi);
    return {point_nm:point,e_v_m:e,h_a_m:h,poynting_w_m2:flux};
  });
  if (![pupil_power_w,power,maxPhase].every(Number.isFinite)) throw Error('unresolved power or phase');
  return {pupil_power_w,samples,diagnostics:{rings,azimuths:count,
    outer_ring_power_fraction:power?last/power:null,
    phase_step_bound_rad:maxPhase,phase_sampling_warning:maxPhase>Math.PI,
    pupil_radius_nm:f*sinMax}};
};
