"use strict";

const dotPair=([a,b])=>a*a+b*b;
const tau = 2*Math.PI;
const positive = x => Number.isFinite(x) && x>0;
const array = (n,f) => Array.from({length:n},(_,i)=>f(i));
const mul = ([x,y],[a,b]) => [x*a-y*b,x*b+y*a];
const sub = ([x,y],[a,b]) => [x-a,y-b];
const div = ([x,y],[a,b]) => [(x*a+y*b)/(a*a+b*b),(y*a-x*b)/(a*a+b*b)];
const phase = t => [Math.cos(t),Math.sin(t)];
const at = (x,i) => [x[i],x[i+1]];
function put(x,i,[a,b]) { x[i]=a; x[i+1]=b; }

function dot(x,y) {
  let a=0,b=0;
  for (let i=0;i<x.length;i+=2) {
    a+=x[i]*y[i]+x[i+1]*y[i+1];
    b+=x[i]*y[i+1]-x[i+1]*y[i];
  }
  return [a,b];
}
const norm = x => Math.sqrt(dot(x,x)[0]);

function axpy(y,[a,b],x) {
  for (let i=0;i<x.length;i+=2) {
    y[i]+=a*x[i]-b*x[i+1];
    y[i+1]+=b*x[i]+a*x[i+1];
  }
}

// Complex symmetric five-point stencil, stored as diagonal and two upper bands.
// The incomplete LDL^T factor can retain one extra band without changing apply().
function stencil(nx,nz,margin,pml,strength,k2,edges,face,fill) {
  const stride=2*nx, n=stride*nz;
  const vector=()=>new Float64Array(n);
  const diag=vector(), right=vector(), down=vector();
  function stretch(i,size) {
    const depth=Math.max(0,pml-i-0.5,pml+i+0.5-size);
    return [1,strength*(depth/pml)**2];
  }
  for (let z=0;z<nz;z++) for (let x=0;x<nx;x++) {
    const i=z*stride+2*x;
    const sx=stretch(x,nx), sz=stretch(z,nz);
    const j=z-margin;
    const scale=(v,k)=>face?v.map(a=>a*face(j,k)):v;
    const xFace=u=>scale(div(sz,stretch(u,nx)),j);
    const zFace=u=>scale(div(sx,stretch(u,nz)),j+2*(u-z));
    const r=xFace(x+0.5), d=zFace(z+0.5);
    const value=mul(mul(sx,sz),k2(x-margin,z-margin));
    const faces=[r,d,xFace(x-0.5),zFace(z-0.5)];
    put(diag,i,value.map((v,j)=>faces.reduce((a,f)=>a+f[j],-v)));
    if (x<nx-1) put(right,i,[-r[0],-r[1]]);
    if (z<nz-1) put(down,i,[-d[0],-d[1]]);
  }
  // Material bonds are strictly inside the unstretched region. Replace
  // [1,-1;-1,1] by its multiple using the harmonic face coefficient.
  for (const {a,b,contrast} of edges) {
    const band=b.i-a.i===2 ? right : down;
    put(diag,a.i,sub(at(diag,a.i),contrast));
    put(diag,b.i,sub(at(diag,b.i),contrast));
    band[a.i]+=contrast[0];
    band[a.i+1]+=contrast[1];
  }
  // Complex products in the inner loops use interleaved Float64Array storage.
  function apply(x,y) {
    for (let i=0;i<n;i+=2) {
      let a=diag[i]*x[i]-diag[i+1]*x[i+1], b=diag[i]*x[i+1]+diag[i+1]*x[i];
      if (i>0) {
        a+=right[i-2]*x[i-2]-right[i-1]*x[i-1];
        b+=right[i-2]*x[i-1]+right[i-1]*x[i-2];
      }
      if (i+2<n) {
        a+=right[i]*x[i+2]-right[i+1]*x[i+3];
        b+=right[i]*x[i+3]+right[i+1]*x[i+2];
      }
      if (i>=stride) {
        const j=i-stride;
        a+=down[j]*x[j]-down[j+1]*x[j+1];
        b+=down[j]*x[j+1]+down[j+1]*x[j];
      }
      if (i+stride<n) {
        const j=i+stride;
        a+=down[i]*x[j]-down[i+1]*x[j+1];
        b+=down[i]*x[j+1]+down[i+1]*x[j];
      }
      y[i]=a; y[i+1]=b;
    }
  }

  const inverse=vector(),cross=fill?vector():null;
  const side=fill?right.slice():right,vertical=down;
  const bands=fill?[[side,2],[cross,stride-2],[vertical,stride]]:[[right,2],[down,stride]];
  for (let i=0;i<n;i+=2) {
    let pivot=at(diag,i);
    for (const [band,offset] of bands) if(i>=offset) {
      const j=i-offset;
      const v=at(band,j);
      pivot=sub(pivot,mul(mul(v,v),at(inverse,j)));
    }
    if (!(Math.hypot(...pivot)>1e-13)) return {apply,vector,stride};
    put(inverse,i,div([1,0],pivot));
    if(fill&&i+stride<n) {
      // Eliminate i. Keep R-D (stride-2) and C-D (2), drop R-C.
      const scaled=mul(at(vertical,i),at(inverse,i));
      put(cross,i+2,sub(at(cross,i+2),mul(at(side,i),scaled)));
      put(side,i+stride-2,sub(at(side,i+stride-2),mul(at(cross,i),scaled)));
    }
  }
  function precondition(x,y) {
    for (let i=0;i<n;i+=2) {
      let a=x[i],b=x[i+1];
      if (i>0) {
        a-=side[i-2]*y[i-2]-side[i-1]*y[i-1];
        b-=side[i-2]*y[i-1]+side[i-1]*y[i-2];
      }
      if (cross&&i>=stride-2) {
        const j=i-stride+2;
        a-=cross[j]*y[j]-cross[j+1]*y[j+1];
        b-=cross[j]*y[j+1]+cross[j+1]*y[j];
      }
      if (i>=stride) {
        const j=i-stride;
        a-=down[j]*y[j]-down[j+1]*y[j+1];
        b-=down[j]*y[j+1]+down[j+1]*y[j];
      }
      y[i]=inverse[i]*a-inverse[i+1]*b;
      y[i+1]=inverse[i]*b+inverse[i+1]*a;
    }
    for (let i=n-2;i>=0;i-=2) {
      let a=0,b=0;
      if (i+2<n) {
        a+=side[i]*y[i+2]-side[i+1]*y[i+3];
        b+=side[i]*y[i+3]+side[i+1]*y[i+2];
      }
      if (cross&&i+stride-2<n) {
        const j=i+stride-2;
        a+=cross[i]*y[j]-cross[i+1]*y[j+1];
        b+=cross[i]*y[j+1]+cross[i+1]*y[j];
      }
      if (i+stride<n) {
        const j=i+stride;
        a+=down[i]*y[j]-down[i+1]*y[j+1];
        b+=down[i]*y[j+1]+down[i+1]*y[j];
      }
      y[i]-=inverse[i]*a-inverse[i+1]*b;
      y[i+1]-=inverse[i]*b+inverse[i+1]*a;
    }
  }
  return {apply,precondition,vector,stride};
}

// Right-preconditioned BiCGStab. Verify convergence with the original stencil.
function solve({apply,precondition,vector},rhs,rtol,limit) {
  const x=vector(), r=rhs.slice(), p=vector(), v=vector(), t=vector(), y=vector();
  const initial=norm(rhs);
  if (!Number.isFinite(initial)) throw Error("unresolved source scaling");
  let iterations=0;
  function finish(status) {
    apply(x,t);
    axpy(t,[-1,0],rhs);
    const residual=initial ? norm(t)/initial : 0;
    if (!Number.isFinite(residual)) return {status:"breakdown",iterations,relative_residual:null};
    if (residual<=rtol) return {status:"converged",iterations,relative_residual:residual,x};
    return {status,iterations,relative_residual:residual};
  }
  if (!initial) return finish("empty");
  if (!precondition) return finish("pivot_breakdown");
  let rho=[1,0], alpha=[1,0], omega=[1,0];
  while (iterations<limit) {
    const next=dot(rhs,r);
    if (!iterations) p.set(r);
    else {
      const beta=mul(div(next,rho),div(alpha,omega));
      axpy(p,[-omega[0],-omega[1]],v);
      y.set(r);
      axpy(y,beta,p);
      p.set(y);
    }
    iterations++;
    rho=next;
    precondition(p,y);
    apply(y,v);
    alpha=div(rho,dot(rhs,v));
    if (!alpha.every(Number.isFinite)) return finish("breakdown");
    axpy(x,alpha,y);
    axpy(r,[-alpha[0],-alpha[1]],v);
    if (norm(r)<=rtol*initial) return finish("residual_drift");
    precondition(r,y);
    apply(y,t);
    omega=div(dot(t,r),dot(t,t));
    if (!omega.every(Number.isFinite)) return finish("breakdown");
    axpy(x,omega,y);
    axpy(r,[-omega[0],-omega[1]],t);
    if (norm(r)<=rtol*initial) return finish("residual_drift");
  }
  return finish("iteration_limit");
}


// Absolute peak phasors, exp(-i omega t). The normalized TM scalar uses
// unit incident Hy, while the TE scalar uses unit incident Ey.
function absorptionMap(spec,tm,cells,box,nb,k0,h,absorption,extinction,flux,scattering) {
  const {source,incident_W_m2:I,length_y_m:L,center_m:center}=spec;
  const Z0=376.730313, side=h*1e-9, volume=side*side*L;
  const nz=cells.length, nx=cells[0].length;
  const spacing_m=[side,L,side], shape=[nx,1,nz];
  const origin_m=center.map((v,i)=>v-shape[i]*spacing_m[i]/2);
  if (!positive(volume)||!origin_m.every((a,i)=>Number.isFinite(a)&&
      a+spacing_m[i]/2>a&&Number.isFinite(a+shape[i]*spacing_m[i])&&
      a+shape[i]*spacing_m[i]>a+(shape[i]-0.5)*spacing_m[i]))
    throw Error("unresolved SI volume or coordinates");
  const scaled=(z,f)=>[z[0]*f,z[1]*f];
  const intensity=([a,b])=>a*a+b*b;
  const E0=Math.sqrt(2*I*Z0/nb), H0=Math.sqrt(2*I*nb/Z0);
  const field={};
  if (tm) {
    field.Hy_A_m=cells.map(row=>row.map(c=>scaled(c.field,H0)));
    // E = i curl(H)/(omega epsilon). Each face has one continuous
    // tangential electric component from the two half-cell fluxes.
    function face(a,b,sign) {
      const gradient=sub(b.field,a.field);
      if (a.faces||b.faces) {
        const key=sign>0?"x_plus":"z_plus", other=sign>0?"x_minus":"z_minus";
        const g=a.faces?.[key]?.coefficient??b.faces?.[other]?.coefficient??[1,0];
        const [u,v]=mul(gradient,g);
        return scaled([-v,u],sign*Z0*H0/(nb*nb*k0*h));
      }
      const sum=[a.eps[0]+b.eps[0],a.eps[1]+b.eps[1]];
      const [u,v]=div(gradient,sum);
      return scaled([-v,u],sign*2*Z0*H0/(k0*h));
    }
    field.Ex_V_m=array(nz+1,j=>array(nx,i=>face(box[j][i+1],box[j+1][i+1],-1)));
    field.Ez_V_m=array(nz,j=>array(nx+1,i=>face(box[j+1][i],box[j+1][i+1],1)));
  } else {
    field.Ey_V_m=cells.map(row=>row.map(c=>scaled(c.field,E0)));
  }
  const generation_W_m3=[], effective_conductivity_S_m=[], power_W=[];
  const half_cell_W=tm ? {x_minus:[],x_plus:[],z_minus:[],z_plus:[]} : null;
  let total_W=0,cell_l1_error_W=0;
  const factor=1e-9*I*L;
  for (let j=0;j<nz;j++) for (let i=0;i<nx;i++) {
    const cell=cells[j][i];
    const sigma=k0*1e9/Z0*cell.eps[1];
    let q;
    if (tm) {
      const parts={x_minus:field.Ez_V_m[j][i],x_plus:field.Ez_V_m[j][i+1],
                   z_minus:field.Ex_V_m[j][i],z_plus:field.Ex_V_m[j+1][i]};
      q=0;
      for (const [face,E] of Object.entries(parts)) {
        const local=cell.faces?k0*1e9/Z0*(cell.faces[face]?.weight??0):sigma;
        const density=local*intensity(E)/4;
        half_cell_W[face].push(density*volume);
        q+=density;
      }
    } else q=sigma*intensity(field.Ey_V_m[j][i])/2;
    const watts=q*volume;
    effective_conductivity_S_m.push(sigma);
    generation_W_m3.push(q);
    power_W.push(watts);
    total_W+=watts;
    cell_l1_error_W+=Math.abs(watts-cell.loss*factor);
  }
  const grid={frame:"bench",origin_m,shape,spacing_m,generation_W_m3};
  const cross_section_W=absorption*factor;
  const cross_section_error_W=total_W-cross_section_W;
  const flux_error_W=(extinction-flux)*factor-total_W;
  const far_field_error_W=(extinction-scattering)*factor-total_W;
  if (![E0,H0,total_W,cell_l1_error_W,cross_section_error_W,flux_error_W,
        far_field_error_W].every(Number.isFinite)||!positive(factor))
    throw Error("unresolved absolute power");
  return {source,incident_W_m2:I,length_y_m:L,center_m:center,grid,field,
    incident_E_V_m:E0,incident_H_A_m:H0,
    effective_conductivity_S_m:tm&&cells[0][0].faces?null:effective_conductivity_S_m,
    cell_volume_m3:volume,
    half_cell_W,power_W,total_W,cross_section_W,cross_section_error_W,cell_l1_error_W,
    flux_error_W,far_field_error_W};
}


// Area of a disk clipped to a rectangle, via signed quadrant primitives.
function diskGeometry(disk,h) {
  if (!disk||typeof disk!=="object") throw Error("invalid disk");
  const {shape_zx,radius_nm:r,n,center_xz_nm:center=[0,0]}=disk;
  if (!Array.isArray(shape_zx)||shape_zx.length!==2||
      !shape_zx.every(q=>Number.isSafeInteger(q)&&q>0)||shape_zx[0]*shape_zx[1]>65536||
      !Array.isArray(center)||center.length!==2||!center.every(Number.isFinite)||!positive(r))
    throw Error("invalid disk shape, center or radius");
  const [nz,nx]=shape_zx, [cx,cz]=center;
  if (Math.abs(cx)+r>nx*h/2||Math.abs(cz)+r>nz*h/2)
    throw Error("disk must fit inside the physical grid");
  function primitive(u) {
    return (u*Math.sqrt(Math.max(0,1-u*u))+Math.asin(u))/2;
  }
  function quadrant(x,z) {
    const a=Math.min(1,Math.abs(x)/r), b=Math.min(1,Math.abs(z)/r);
    const t=Math.sqrt(1-b*b);
    return Math.sign(x*z)*(a<=t?a*b:t*b+primitive(a)-primitive(t));
  }
  function fraction(x,z,w,d) {
    const l=x-w/2, u=x+w/2, b=z-d/2, t=z+d/2;
    if (Math.hypot(Math.max(0,Math.abs(x)-w/2),Math.max(0,Math.abs(z)-d/2))>=r) return 0;
    if (Math.hypot(Math.abs(x)+w/2,Math.abs(z)+d/2)<=r) return 1;
    const area=quadrant(u,t)-quadrant(l,t)-quadrant(u,b)+quadrant(l,b);
    return Math.min(1,Math.max(0,area*r*r/(w*d)));
  }
  function cell(i,j) {
    const x=(i-(nx-1)/2)*h-cx, z=(j-(nz-1)/2)*h-cz;
    return {x,z,f:fraction(x,z,h,h)};
  }
  return {cell,fraction,indices:array(nz,()=>array(nx,()=>n))};
}

module.exports=input=>open2d(input);
// Internal source readout for a normal-incidence lattice comparison.
module.exports.normalLattice=(input,readout)=>open2d(input,readout);
module.exports.angular=(input,beam)=>open2d(input,null,beam);
function open2d({wavelength_nm,pitch_nm:h,disk,indices,background_n:nb=1,
    angle_deg=0,polarization="TE",directions=128,padding_cells:pad=6,pml_cells:pml=12,
    incidence_coordinate='phase',glass_pupil,incidence_side='host',escape_panels,extra_fill=false,substrate_n:ns,gap_nm=0,absorption,pml_strength=3,rtol=1e-8,max_iterations=500},readout,beam) {
  if (absorption!==undefined && (typeof absorption?.source!=="string" ||
      !absorption.source.trim() || !positive(absorption.incident_W_m2) ||
      !positive(absorption.length_y_m) || !Array.isArray(absorption.center_m) ||
      absorption.center_m.length!==3 || !absorption.center_m.every(Number.isFinite)))
    throw Error("absorption requires source, incident_W_m2, length_y_m and bench center_m");
  const tm=polarization==="TM";
  if (!tm && polarization!=="TE") throw Error("expected TE (Ey) or TM (Hy)");
  if (![wavelength_nm,h,nb,pml_strength,rtol].every(positive)||rtol>=1||
      !Number.isFinite(angle_deg)||Math.abs(angle_deg)>360||
      ![directions,pad,pml,max_iterations].every(Number.isSafeInteger)||
      pad<2||pml<2||directions<4||directions>4096||max_iterations<1||max_iterations>10000)
    throw Error("invalid optical, angular, PML or solver settings");
  if (disk!==undefined&&indices!==undefined) throw Error("choose disk or indices");
  const geometry=disk===undefined?null:diskGeometry(disk,h);
  if (geometry) indices=geometry.indices;
  const width=indices?.[0]?.length, height=indices?.length, margin=pad+pml;
  if(typeof extra_fill!=='boolean')throw Error('Invalid extra_fill');
  if(escape_panels!==undefined&&ns===undefined)throw Error("Lattice escape requires substrate_n");
  if(ns===undefined&&incidence_coordinate!=='phase')throw Error('Coordinate requires substrate_n');
  if(incidence_side!=='host'&&(incidence_side!=='substrate'||ns===undefined))
    throw Error('Specify host or substrate incidence and substrate_n');
  const supported=ns!==undefined,gap=Math.round(gap_nm/h);
  if(!Number.isFinite(gap_nm)||gap_nm<0||!Number.isSafeInteger(gap)||Math.abs(gap_nm/h-gap)>1e-9||
     (!supported&&gap_nm!==0)||(supported&&(!positive(ns)||ns<nb||Math.abs(angle_deg)>=90||
     geometry||beam||readout||absorption!==undefined)))
    throw Error("Use an aligned substrate, plane incidence and rectangular cells");
  const nx=width+2*margin, nz=height+2*margin+gap;
  if (!Array.isArray(indices)||!width||!indices.every(r=>Array.isArray(r)&&r.length===width)||
      nx*nz>65536||width*height*directions>2e7) throw Error("invalid or oversized grid");
  const k0=tau/wavelength_nm, k=k0*nb, step=k*h;
  if (!positive(step*step)) throw Error("unresolved optical scale");
  const plate=supported?require('./openplate.cjs')(ns/nb,step,angle_deg,tm,height,gap,incidence_side==='substrate',incidence_coordinate):null;
  if(glass_pupil!==undefined) {
    if(incidence_side!=='substrate'||angle_deg!==0)
      throw Error('Use substrate incidence without a separate angle for glass_pupil');
    const beam=require('./latticepupil.cjs')(glass_pupil,ns/nb,step,h,tm,height,gap,(width+2)*(height+2),incidence_coordinate);
    if(beam.bins&&escape_panels===undefined)throw Error('Glass bins require escape_panels');
    plate.bins=beam.bins;
    plate.incident=beam.field;
    plate.illumination=beam.rays;
    plate.background=beam.background;
  }
  let maxIndex=ns??nb;
  const cells=indices.map((row,z)=>row.map((index,x)=>{
    const pair=typeof index==="number"?[index,0]:index;
    if (!Array.isArray(pair)||pair.length!==2||!positive(pair[0])||
        !Number.isFinite(pair[1])||pair[1]<0) throw Error("expected passive n or [n,k]");
    maxIndex=Math.max(maxIndex,Math.hypot(...pair));
    const material=mul(pair,pair), patch=geometry?.cell(x,z);
    if (geometry&&!positive(material[0])) throw Error("disk requires positive real permittivity");
    const f=patch?.f??1;
    const eps=geometry?[nb*nb+f*(material[0]-nb*nb),f*material[1]]:material;
    const V=[(eps[0]-nb*nb)*(k0*h)**2,eps[1]*(k0*h)**2];
    const faces=tm&&geometry?{}:null;
    return {V,eps,patch,material,faces,x:(x-(width-1)/2)*step,z:(z-(height-1)/2)*step,
      i:2*((z+margin)*nx+x+margin)};
  }));
  const background=[step*step,0];
  // Include a one-cell background halo in TM: the contrast gradient
  // excites both endpoints of every material interface, including outside.
  const box=tm ? array(height+2,j=>array(width+2,i=>cells[j-1]?.[i-1]??{
    eps:[nb*nb*(plate?plate.index(j-1):1),0],x:(i-(width+1)/2)*step,z:(j-(height+1)/2)*step,
    i:2*((j-1+margin)*nx+i-1+margin)
  })) : cells;
  const edges=[];
  function connect(a,b) {
    if (!b) return;
    const row=c=>Math.floor(c.i/(2*nx))-margin;
    const host=c=>nb*nb*(plate?plate.index(row(c)):1);
    if (a.eps[0]===host(a) && b.eps[0]===host(b) && !a.eps[1] && !b.eps[1]) return;
    let coefficient=div([2*nb*nb,0],[a.eps[0]+b.eps[0],a.eps[1]+b.eps[1]]);
    let wa=a.eps[1], wb=b.eps[1];
    if (geometry) {
      // Average a locally planar interface over the two half-cell patches.
      // Project the normal and tangential coefficients onto this bond.
      // The five-point stencil neglects the off-diagonal tensor terms.
      const axis=b.i-a.i===2?0:1;
      const dx=axis===0?h/2:0, dz=axis===1?h/2:0;
      const p=a.patch??b.patch;
      const x=p.x+(a.patch?dx:-dx), z=p.z+(a.patch?dz:-dz);
      const left=a.patch?geometry.fraction(x-dx/2,z-dz/2,h-dx,h-dz):0;
      const right=b.patch?geometry.fraction(x+dx/2,z+dz/2,h-dx,h-dz):0;
      const f=(left+right)/2;
      if (!f) return;
      const eps=a.material??b.material;
      const harmonic=div([nb*nb,0],[nb*nb+f*(eps[0]-nb*nb),f*eps[1]]);
      const pure=div([nb*nb,0],eps);
      const q=x*x+z*z ? (axis===0?x*x:z*z)/(x*x+z*z) : 0.5;
      coefficient=[q*harmonic[0]+(1-q)*(1-f+f*pure[0]),
                   q*harmonic[1]+(1-q)*f*pure[1]];
      const loss=eps[1]*(q*dotPair(harmonic)+(1-q)*dotPair(pure))/dotPair(coefficient);
      wa=loss*left; wb=loss*right;
      const plus=axis===0?"x_plus":"z_plus", minus=axis===0?"x_minus":"z_minus";
      if (a.faces) a.faces[plus]={coefficient,weight:wa};
      if (b.faces) b.faces[minus]={coefficient,weight:wb};
    }
    if (!coefficient.every(Number.isFinite)) throw Error("unresolved inverse permittivity");
    edges.push({a,b,wa,wb,coefficient,contrast:sub([plate?plate.face(row(a),row(b)):1,0],coefficient)});
  }
  if (tm) box.forEach((row,j)=>row.forEach((a,i)=>{
    connect(a,row[i+1]);
    connect(a,box[j+1]?.[i]);
  }));
  const system=stencil(nx,nz,margin,pml,pml_strength,(x,z)=>{
    const cell=cells[z]?.[x];
    if(!tm&&plate&&!cell)return [background[0]*plate.index(z),0];
    return !tm&&cell?[background[0]+cell.V[0],cell.V[1]]:background;
  },edges,tm&&plate?plate.face:null,extra_fill);
  const rhs=system.vector(), list=box.flat();
  function incident(c,deg) {
    const a=deg*tau/360;
    return phase(c.x*Math.sin(a)+c.z*Math.cos(a));
  }
  for (const c of list) {
    c.incident=plate?plate.incident(c):beam ? beam.incident(c) : readout ? phase(c.z*2*Math.asin(step/2)/step) : incident(c,angle_deg);
    if (!tm) put(rhs,c.i,mul(c.V,c.incident));
  }
  for (const {a,b,contrast} of edges) {
    const value=mul(contrast,sub(a.incident,b.incident));
    for (let j=0;j<2;j++) {
      rhs[a.i+j]+=value[j];
      rhs[b.i+j]-=value[j];
    }
  }
  const {x,...iteration}=solve(system,rhs,rtol,max_iterations);
  const diagnostics={polarization,extra_fill,...iteration,rtol,max_iterations,grid_zx:[nz,nx],padding_cells:pad,
    pml_cells:pml,pml_strength,pml_width_wavelengths:pml*step/tau,
    padding_wavelengths:pad*step/tau,min_cells_per_wavelength:wavelength_nm/(maxIndex*h)};
  if (geometry) {
    const fill_fraction=cells.map(row=>row.map(c=>c.patch.f));
    const area_nm2=fill_fraction.flat().reduce((s,f)=>s+f,0)*h*h;
    diagnostics.disk={fill_fraction,area_nm2,area_error_nm2:area_nm2-Math.PI*disk.radius_nm**2};
  }
  if (!x) return diagnostics;
  let absorption_nm=0;
  for (const c of list) {
    c.field=[x[c.i]+c.incident[0],x[c.i+1]+c.incident[1]];
    c.source=tm ? [0,0] : mul(c.V,c.field);
    c.loss=tm ? 0 : c.V[1]*(c.field[0]**2+c.field[1]**2)/k;
  }
  // Equivalent dipoles from the total Hy gradient. Split the bond loss
  // into two half-cell losses using the shared normal flux.
  for (const {a,b,contrast,coefficient,wa,wb} of edges) {
    const delta=sub(a.field,b.field);
    const value=mul(contrast,delta);
    for (let j=0;j<2;j++) {
      a.source[j]+=value[j];
      b.source[j]-=value[j];
    }
    const [u,v]=mul(coefficient,delta);
    const weight=(u*u+v*v)/(2*k*nb*nb);
    a.loss+=weight*wa;
    b.loss+=weight*wb;
  }
  for (const c of list) absorption_nm+=c.loss;
  if (readout) return readout({diagnostics,list,absorption_nm,cells});
  function far(deg) {
    let re=0,im=0;
    for (const c of list) {
      const [u,v]=mul(c.source,incident(c,deg+180));
      re+=u; im+=v;
    }
    return {angle_deg:deg,F:[re,im],differential_nm_per_rad:(re*re+im*im)/(4*tau*k)};
  }
  const far_field=plate?null:beam ? beam.nodes.map(v=>far(v.deg)) : array(directions,j=>far(j*360/directions));
  const scattering_nm=plate?null:beam ? far_field.reduce((s,f,i)=>s+f.differential_nm_per_rad*beam.nodes[i].weight,0)
    : far_field.reduce((s,f)=>s+f.differential_nm_per_rad,0)*tau/directions;
  const extinction_nm=plate?list.reduce((s,c)=>s+c.incident[0]*c.source[1]-c.incident[1]*c.source[0],0)/k:beam ? beam.extinction(far_field)/k : far(angle_deg).F[1]/k;

  // Independent net scattered flux through all bonds leaving the source box.
  let flux=0;
  function bond(i,j) {
    const row=n=>Math.floor(n/(2*nx))-margin;
    const coefficient=plate&&tm?plate.face(row(i),row(j)):1;
    flux+=coefficient*(x[i]*x[j+1]-x[i+1]*x[j]);
  }
  for (const row of box) {
    bond(row[0].i,row[0].i-2);
    bond(row.at(-1).i,row.at(-1).i+2);
  }
  for (const c of box[0]) bond(c.i,c.i-system.stride);
  for (const c of box.at(-1)) bond(c.i,c.i+system.stride);
  const flux_scattering_nm=flux/k;
  const balance_error_nm=plate?null:extinction_nm-scattering_nm-absorption_nm;
  const flux_balance_error_nm=extinction_nm-flux_scattering_nm-absorption_nm;
  if (!Number.isFinite(flux_balance_error_nm)||(!plate&&!Number.isFinite(balance_error_nm)))
    throw Error("unresolved flux");
  if(plate&&escape_panels!==undefined) {
    const escape=require('./plateescape.cjs')(list,step,k,ns/nb,tm,height,gap,escape_panels,plate.illumination,plate.bins);
    diagnostics.escape={...escape,minus_flux_nm:escape.scattering_nm-flux_scattering_nm};
  }
  if(glass_pupil!==undefined) {
    const factor=glass_pupil.power_W*ns/wavelength_nm;
    const absorbed_W=absorption_nm*factor;
    if(!Number.isFinite(factor+absorbed_W)||!(factor>0))throw Error('Invalid pupil power scale');
    diagnostics.beam={absorbed_W,cell_absorbed_W:cells.map(row=>row.map(c=>c.loss*factor)),
      flux_scattered_W:flux_scattering_nm*factor,extinction_W:extinction_nm*factor};
    if(diagnostics.escape) {
      const e=diagnostics.escape,P=glass_pupil.power_W;
      const side=(background,scattered,cross)=>({background_W:P*background,
        scattered_W:scattered*factor,interference_W:P*cross,total_W:P*(background+cross)+factor*scattered});
      const upper=side(1-plate.background.bare_reflected,e.upper_nm,e.interference.upper);
      const lower=side(plate.background.bare_reflected,e.ordinary_nm+e.supercritical_nm,e.interference.lower);
      if(plate.bins) {
        const bins=plate.bins.map(b=>({range_deg:b.range_deg,coordinate:b.coordinate,
          gradient_range_deg:b.gradient_rad.map(t=>t*180/Math.PI),...side(b.direct,b.scattered,b.cross),
          scattering_change_W:factor*b.change}));
        diagnostics.beam.glass_bins=bins;
        diagnostics.beam.glass_minus_lower_W=bins.reduce((sum,b)=>sum+b.total_W,0)-lower.total_W;
      }
      diagnostics.beam.ports={upper,lower,balance_W:P-upper.total_W-lower.total_W-absorbed_W,
        optical_theorem_W:extinction_nm*factor+upper.interference_W+lower.interference_W};
    }
  }
  if(plate)return {...diagnostics,substrate_n:ns,gap_nm,background:plate.background,
    [tm?"Hy":"Ey"]:cells.map(row=>row.map(c=>c.field)),
    cell_absorption_nm:cells.map(row=>row.map(c=>c.loss)),absorption_nm,
    extinction_nm,flux_scattering_nm,flux_balance_error_nm};
  if (absorption!==undefined)
    diagnostics.absorption=absorptionMap(absorption,tm,cells,box,nb,k0,h,absorption_nm,
      extinction_nm,flux_scattering_nm,scattering_nm);
  return {...diagnostics,[tm?"Hy":"Ey"]:cells.map(row=>row.map(c=>c.field)),
    cell_absorption_nm:cells.map(row=>row.map(c=>c.loss)),absorption_nm,far_field,
    scattering_nm,extinction_nm,flux_scattering_nm,balance_error_nm,flux_balance_error_nm};
};
