"use strict";
const finite=require("./finite.cjs");
const pi=Math.PI,one=[1,0],zero=()=>[0,0];
const norm=([a,b])=>a*a+b*b;
const scale=([a,b],x)=>[x*a,x*b];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const add=([a,b],[c,d])=>[a+c,b+d];
const sub=([a,b],[c,d])=>[a-c,b-d];
const conj=([a,b])=>[a,-b];
const div=(x,y)=>scale(mul(x,conj(y)),1/norm(y));
const phase=x=>[Math.cos(x),Math.sin(x)];
const positive=x=>Number.isFinite(x)&&x>0;
// Eight-point Gauss-Legendre on each of N panels.
function integrate(end,N,visit) {
  const half=end/(2*N);
  for (let j=0;j<N;j++) for (const [node,weight] of [
    [.1834346424956498,.362683783378362],
    [.525532409916329,.3137066458778873],
    [.7966664774136267,.2223810344533745],
    [.9602898564975363,.1012285362903763]]) {
    for (const sign of [-1,1]) visit(half*(2*j+1+sign*node),half*weight);
  }
}



// Uniform square average of 1/(H+i x)^2 in dimensionless coordinates.
// The mixed primitive is i log(H+i x). H >= 0 and the evaluation point
// is outside the source square. Use pitch units to avoid taking logs
// of the absolute optical scale.
function squareKernel(dx,H,h) {
  const x=dx/h,y=H/h;
  let re=0,im=0;
  for (const s of [-1,1]) for (const t of [-1,1]) {
    const a=x+s/2,b=y+t/2;
    re-=s*t*Math.atan2(a,b);
    im+=s*t*Math.log(Math.hypot(a,b));
  }
  return [re/(h*h),im/(h*h)];
}

// Real electrostatic correction for distinct direct interactions. The
// existing contact term is isotropic for both disk and square on axis.
function directCorrection(dx,dz,step) {
  const H=Math.abs(dz),r2=dx*dx+H*H;
  const [a,b]=squareKernel(dx,H,step);
  const re=(a-(H*H-dx*dx)/(r2*r2))/(2*pi);
  const im=-Math.sign(dz)*(b+2*H*dx/(r2*r2))/(2*pi);
  return [-re,im,im,re];
}

// Unit Ey (TE) or host-impedance-scaled Hy (TM). Positive flux points
// toward the substrate. Keep forward traversals and decaying returns only.
function coating(layers,k,host,m,tm,wavelength) {
  if (!Array.isArray(layers)||!layers.length) throw Error("Provide coating layers")
  const media=layers.map(({thickness_nm:d,n})=>{
    const index=require("./materials.cjs").indexAt(n,wavelength)
    const z=scale(index,1/host)
    if (!positive(d)) throw Error("Expected positive layer thickness_nm")
    return {eps:mul(z,z),depth:k*d}
  })
  if (!media.some(a=>a.eps[1]>0)) throw Error("Require at least one absorbing coating layer")
  return (q,w,v)=>{
    const Y=[w],phaseStep=[]
    for (const {eps,depth} of media) {
      const [a,b]=sub(eps,[q*q,0])
      const r=Math.sqrt((Math.hypot(a,b)+Math.abs(a))/2)
      if (!r) throw Error("Layer exactly at cutoff")
      const z=a>=0?[r,b/(2*r)]:[b/(2*r),r]
      Y.push(tm?div(z,eps):z)
      phaseStep.push(scale(phase(z[0]*depth),Math.exp(-z[1]*depth)))
    }
    Y.push(scale(v,tm?1/(m*m):1))
    const count=media.length,reflection=[],enter=[],back=[]
    for (let i=count;i>=0;i--) {
      const sum=add(Y[i],Y[i+1]),diff=sub(Y[i],Y[i+1])
      back[i]=i===count?zero():mul(mul(phaseStep[i],phaseStep[i]),reflection[i+1])
      const denom=add(sum,mul(diff,back[i]))
      reflection[i]=div(add(diff,mul(sum,back[i])),denom)
      enter[i]=div(scale(Y[i],2),denom)
    }
    let wave=one
    const loss=media.map((_,i)=>{
      const flux=(a,b)=>mul(conj(add(a,b)),mul(Y[i+1],sub(a,b)))[0]
      const left=mul(wave,enter[i])
      wave=mul(left,phaseStep[i])
      return flux(left,mul(left,back[i]))-flux(wave,mul(wave,reflection[i+1]))
    })
    const exit=mul(wave,enter[count])
    const transfer=scale(mul(div(v,w),exit),tm?1/m:1)
    return {r:reflection[0],loss,transfer,exit}
  }
}

// Interface at z=0, finite cells in z<0. w,v are longitudinal
// wave numbers in units of host k, Im >= 0 on both sides.
function interfaceKernel(input,m,gap,panels,beam) {
  return finite.background(input,({cells,k,step,nx,nz,tm,dim,angle_deg})=>{
    const rule=input.tm_cell===undefined?"point":input.tm_cell;
    if (!["point","image","square"].includes(rule)||(!tm&&rule!=="point"))
      throw Error("tm_cell requires point, or image/square for TM");
    const stack=input.layers===undefined?null:
      coating(input.layers,k,input.background_n??1,m,tm,input.wavelength_nm)
    if (stack&&(rule!=="point"||beam||input.incidence_side==="substrate"))
      throw Error("Coated substrate requires host plane incidence and point cells")
    const U=Math.sqrt((m-1)*(m+1)),M=m*m;
    const rho=(M-1)/(M+1);
    const correctImage=rule!=="point"&&U>0;
    const height=k*gap+nz*step/2;
    if (height>12||!positive(step)) throw Error("require k times center height ≤ 12");
    const depth=cells.map(c=>height-c.z);
    const reflect=(w,v)=>div(sub(scale(w,tm?M:1),v),add(scale(w,tm?M:1),v));
    const s=Math.sin(angle_deg*pi/180),c=Math.cos(angle_deg*pi/180);
    const r=reflect([c,0],[Math.hypot(U,c),0]);
    const illumination=beam?beam(k,panels):[{s,c,r,A:one,W:1}]
    const below=input.incidence_side==='substrate'
    if(input.incidence_side!==undefined&&!below&&input.incidence_side!=='host')
      throw Error("Specify host or substrate illumination")
    for(const node of illumination){
      if(below){
        const q=m*node.s,v=m*node.c
        const w=Math.abs(q)<=1?[Math.sqrt(1-q*q),0]:[0,Math.sqrt(q*q-1)]
        const Y=scale(w,tm?M:1)
        Object.assign(node,{q,v,w,r:div(sub([v,0],Y),add([v,0],Y))})
      }else{
        node.v=Math.hypot(U,node.c)
        if (stack) {
          node.spec=stack(node.s,[node.c,0],[node.v,0])
          node.r=node.spec.r
        } else node.r=reflect([node.c,0],[node.v,0])
      }
    }
    const drive=cells.flatMap((a,i)=>{
      const field=Array.from({length:dim},zero)
      if(below){
        for(const {q,v,w,r,W,A} of illumination){
          const wave=scale(phase(q*a.x+w[0]*depth[i]),Math.exp(-w[1]*depth[i]))
          const scalar=scale(mul(mul(A,add(one,r)),wave),W*(tm?Math.sqrt(m):1/Math.sqrt(m)))
          const components=tm?[scale(mul(w,scalar),-1),scale(scalar,-q)]:[scalar]
          components.forEach((u,j)=>field[j]=add(field[j],u))
        }
        return field
      }
      for(const {s,c,r,A,W} of illumination){
        const inc=phase(s*a.x-c*depth[i]),back=mul(r,phase(s*a.x+c*depth[i]));
        const wave=tm?[scale(sub(inc,back),c),scale(add(inc,back),-s)]:[add(inc,back)];
        wave.forEach((v,j)=>field[j]=add(field[j],scale(mul(A,v),W)))
      }
      return field
    });
    // The Sommerfeld factor i dq/(4π w) becomes i dθ/(4π) on
    // the propagating branch and du/(4π q) for w = i u.
    const modes=[],staticModes=[];
    function append(q,w,v,dqOverW,propagating,lowerWeight) {
      const response=stack?.(q,w,v)
      const reflection=response?response.r:reflect(w,v);
      if (correctImage&&!propagating) {
        // Subtract the exact electrostatic image spectrum u exp(-u H)
        // over the entire imaginary-w axis. Both signs are combined.
        const u=w[1];
        staticModes.push({u,weight:rho*u*q*dqOverW/(2*pi)});
      }
      const factor=scale(mul(propagating?[0,1]:one,reflection),dqOverW/(4*pi));
      for (const sign of [-1,1]) {
        const p=sign*q;
        const tensor=tm?[scale(mul(w,w),-1),scale(w,p),scale(w,-p),[p*p,0]]:[one];
        modes.push({p,w,v,reflection,propagating,lowerWeight,response,
          lossWeight:dqOverW/Math.hypot(...w),
          upperWeight:propagating?dqOverW:0,block:tensor.map(t=>mul(factor,t))});
      }
    }
    integrate(pi/2,panels,(t,W)=>{
      const w=Math.cos(t),v=Math.hypot(U,w);
      append(Math.sin(t),[w,0],[v,0],W,true,W*w/v);
    });
    if (U) {
      integrate(pi/2,panels,(t,W)=>{
        const u=U*Math.sin(t),v=U*Math.cos(t),q=Math.hypot(1,u);
        append(q,[0,u],[v,0],W*v/q,false,W*u/q);
      });
      // The remaining spectrum is evanescent in both half spaces.
      // Truncate after 44 more e-folds at the shallowest center pair.
      const end=Math.acosh(1+44/((2*k*gap+step)*U));
      integrate(end,4*panels,(t,W)=>{
        const u=U*Math.cosh(t),v=U*Math.sinh(t),q=Math.hypot(1,u);
        append(q,[0,u],[0,v],W*v/q,false,0);
      });
    }
    else if (stack) {
      // Equal exterior indices still allow evanescent coupling to the coating.
      integrate(Math.asinh(44/(2*k*gap+step)),4*panels,(t,W)=>{
        const u=Math.sinh(t)
        append(Math.cosh(t),[0,u],[0,u],W,false,0)
      })
    }
    // Horizontal translation and the sum of the depths fix each block.
    const cache=new Map();
    function image(i,j) {
      if (!U&&!stack) return null;
      const key=(Math.floor(i/nx)+Math.floor(j/nx))*2*nx+i%nx-j%nx;
      if (!cache.has(key)) {
        const dx=cells[i].x-cells[j].x,H=depth[i]+depth[j];
        const values=Array.from({length:dim*dim},zero);
        for (const {p,w,block} of modes) {
          const amp=scale(phase(p*dx+w[0]*H),Math.exp(-w[1]*H));
          for (let a=0;a<values.length;a++) values[a]=add(values[a],mul(amp,block[a]));
        }
        if (correctImage) {
          const [re,im]=squareKernel(dx,H,step);
          let a=rho*re/(2*pi),b=rho*im/(2*pi);
          for (const {u,weight} of staticModes) {
            const factor=weight*Math.exp(-u*H);
            a-=factor*Math.cos(u*dx);
            b+=factor*Math.sin(u*dx);
          }
          // Source image reverses the tangential electric dipole.
          values[0][0]+=a; values[1][0]+=b;
          values[2][0]-=b; values[3][0]+=a;
        }
        cache.set(key,values);
      }
      return cache.get(key);
    }
    const directCache=new Map();
    function reflected(i,j) {
      const block=image(i,j);
      if (rule!=="square"||i===j) return block;
      const key=(Math.floor(i/nx)-Math.floor(j/nx))*2*nx+i%nx-j%nx;
      if (!directCache.has(key)) directCache.set(key,directCorrection(
        cells[i].x-cells[j].x,cells[i].z-cells[j].z,step));
      return directCache.get(key).map((v,l)=>add(block?block[l]:zero(),[v,0]));
    }
    function finish({field,sources,loss}) {
      const spectrum=[];
      let upper_nm=0,ordinary_nm=0,supercritical_nm=0;
      function radiation(p,w,v,reflection,propagating,response){
        let down=zero(),up=zero();
        cells.forEach((a,i)=>{
          const A=sources[i*dim],B=sources[i*dim+1];
          const toward=tm?sub(mul(w,A),scale(B,p)):A;
          const propagation=scale(phase(-p*a.x+w[0]*depth[i]),Math.exp(-w[1]*depth[i]));
          down=add(down,mul(toward,propagation));
          if (propagating) {
            const away=tm?scale(add(mul(w,A),scale(B,p)),-1):A;
            up=add(up,mul(away,phase(-p*a.x-w[0]*depth[i])));
          }
        });
        // Saddle-point Jacobian v/w times forward transmission.
        const transfer=response?response.transfer:div(scale(v,tm?2*m:2),add(v,scale(w,tm?M:1)));
        const lower=mul(transfer,down),upper=propagating?add(up,mul(reflection,down)):null;
        return {upper,lower,transfer,down}
      }
      const layerLoss=stack?input.layers.map(()=>0):[]
      for (const {p,w,v,reflection,propagating,upperWeight,lowerWeight,response,lossWeight} of modes) {
        if (!lowerWeight&&!response) continue;
        const {upper,lower,down}=radiation(p,w,v,reflection,propagating,response)
        if (response) response.loss.forEach((x,i)=>{
          layerLoss[i]+=norm(down)*x*lossWeight/(8*pi*k)
        })
        if (!lowerWeight) continue;
        const L=norm(lower)*lowerWeight/(8*pi*k);
        if (propagating) ordinary_nm+=L;
        else supercritical_nm+=L;
        if (upper) upper_nm+=norm(upper)*upperWeight/(8*pi*k);
        spectrum.push({kx_over_k:p,upper,lower,upper_weight_rad:upperWeight,
          lower_weight_rad:lowerWeight,supercritical:!propagating});
      }
      const lower_nm=ordinary_nm+supercritical_nm,scattering_nm=upper_nm+lower_nm;
      const extinction_nm=sources.reduce((a,b,i)=>a+mul(conj(drive[i]),b)[1],0)/k;
      const absorption_nm=loss.reduce((a,b)=>a+b,0);
      const grid=a=>Array.from({length:nz},(_,j)=>a.slice(j*nx,(j+1)*nx));
      const components=tm?{Ex:grid(field.filter((v,i)=>!(i%2))),Ez:grid(field.filter((v,i)=>i%2))}:
        {Ey:grid(field)};
      if(beam){
        const factor=k*(below?m:1)/(2*pi)
        const upper={background:0,scattered:upper_nm*factor,interference:0}
        const lower={background:0,scattered:lower_nm*factor,interference:0}
        if(below)for(const {q,w,v,r,A,W} of illumination){
          const out=radiation(q,w,[v,0],scale(r,-1),w[0]>0)
          const direct=mul(A,r)
          lower.background+=W*norm(direct)
          lower.interference-=W*Math.sqrt(m)*mul(conj(direct),out.lower)[1]/(2*pi)
          if(w[0]>0){
            const transmitted=scale(mul(A,add(one,r)),tm?m:1)
            upper.background+=W*norm(transmitted)*w[0]/v
            upper.interference-=W*Math.sqrt(m)*mul(conj(transmitted),out.upper)[1]/(2*pi)
          }
        }else for(const {s,c,r,v,A,W} of illumination){
          const out=radiation(s,[c,0],[v,0],r,true)
          for(const [side,F,D,weight] of [[upper,out.upper,r,W],[lower,out.lower,out.transfer,W*c/v]]){
            const direct=mul(A,D)
            side.background+=weight*norm(direct)
            side.interference-=weight*mul(conj(direct),F)[1]/(2*pi)
          }
        }
        for(const side of [upper,lower])side.total=side.background+side.scattered+side.interference
        const absorbed=absorption_nm*factor
        return {field,upper,lower,absorbed,
          ...(beam.collect?{glass_bins:beam.collect(k,m,tm,radiation,panels)}:{}),extinction:extinction_nm*factor,
          supercritical:supercritical_nm*factor,center_z_nm:-height/k,
          cells:grid(loss.map(v=>v*factor)),balance:1-upper.total-lower.total-absorbed}
      }
      const coating_nm=layerLoss.reduce((a,b)=>a+b,0)
      const spec=illumination[0].spec
      const coated=stack?{coating_nm,layer_scattered_absorption_nm:layerLoss,
        specular:{R:norm(spec.r),T:norm(spec.exit)*illumination[0].v/(c*(tm?M:1)),
          layer_absorption:spec.loss.map(x=>x/c)}}:{}
      if (spec) {
        // Integrating the plane-wave cross term over x selects q=s.
        // The downward scattered field has Fourier amplitude i down/(2 k c).
        const out=radiation(s,[c,0],[illumination[0].v,0],spec.r,true,spec)
        const upper=-mul(conj(spec.r),out.upper)[1]/k
        const lower=-mul(conj(spec.exit),out.lower)[1]/(k*(tm?m:1))
        const layer=spec.loss.map(x=>-out.down[1]*x/(k*c))
        const excess=layer.map((x,i)=>x+layerLoss[i])
        coated.interference_nm={upper,lower,layer}
        coated.layer_excess_absorption_nm=excess
        coated.excess_balance_nm=upper+lower+scattering_nm+absorption_nm+
          excess.reduce((a,b)=>a+b,0)
      }
      return {field,...components,...coated,spectrum,upper_nm,ordinary_nm,supercritical_nm,lower_nm,scattering_nm,
        extinction_nm,absorption_nm,cell_absorption_nm:grid(loss),
        balance_error_nm:extinction_nm-absorption_nm-scattering_nm-coating_nm,
        center_z_nm:-height/k,reflection:illumination[0].r,
        ...(below?{incidence_side:"substrate",host_kz_over_k:illumination[0].w}:{}),self_reflected:reflected(cells.length-1,cells.length-1)};
    }
    return {drive,reflected,finish};
  });
}

module.exports=function substrate2d(input) {
  const {background_n:host=1,substrate_n:glass,gap_nm:gap,angle_deg=0,
    panels=6,rtol=1e-5}=input;
  if (!positive(glass)||glass<host||glass>4*host||!Number.isFinite(gap)||gap<0||
      !Number.isFinite(angle_deg)||Math.abs(angle_deg)>=90||!Number.isInteger(panels)||
      panels<1||panels>48||!positive(rtol)||rtol>=1)
    throw Error("require 1 ≤ substrate/host ≤ 4, nonnegative gap and forward incidence");
  const m=glass/host;
  const coarse=interfaceKernel(input,m,gap,panels);
  const {field,...fine}=interfaceKernel(input,m,gap,2*panels);
  const change={};
  for (const key of ["upper_nm","ordinary_nm","supercritical_nm","extinction_nm","absorption_nm"])
    change[key]=fine[key]-coarse[key];
  if (input.layers!==undefined) {
    change.coating_nm=fine.coating_nm-coarse.coating_nm
    fine.layer_scattered_absorption_nm.forEach((x,i)=>{
      change["layer_"+i+"_nm"]=x-coarse.layer_scattered_absorption_nm[i]
      change["excess_"+i+"_nm"]=fine.layer_excess_absorption_nm[i]-coarse.layer_excess_absorption_nm[i]
    })
  }
  const power_scale=Math.max(fine.scattering_nm+fine.absorption_nm+(fine.coating_nm??0),
    Math.abs(fine.extinction_nm),Number.MIN_VALUE);
  const power_relative=Math.max(Math.abs(fine.balance_error_nm),Math.abs(fine.excess_balance_nm??0),
    ...Object.values(change).map(Math.abs))/power_scale;
  const field_change=Math.max(...field.map((v,i)=>Math.hypot(...sub(v,coarse.field[i]))));
  const metric=Math.max(power_relative,field_change);
  if (!Number.isFinite(metric)) throw Error("nonfinite substrate response");
  return {...fine,status:metric<=rtol?"computed":"unresolved",
    diagnostics:{tm_cell:input.tm_cell??"point",panels:2*panels,change,power_relative,field_change,metric,rtol}};
};

module.exports.focus=(input,panels,beam)=>{
  const m=input.substrate_n/(input.background_n??1),gap=input.gap_nm
  if(!(m>=1&&m<=4&&positive(input.substrate_n)&&Number.isFinite(gap)&&gap>=0))
    throw Error("Require substrate ratio 1..4 and nonnegative gap")
  return interfaceKernel(input,m,gap,panels,beam)
}
module.exports.integrate=integrate
