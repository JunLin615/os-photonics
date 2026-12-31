"use strict";
// Common Jones vector and optional complex apodization in the incident glass.
const pi=Math.PI;
const mul=([x,y],[u,v])=>[x*u-y*v,x*v+y*u];
const add=([x,y],[u,v])=>[x+u,y+v];
const scale=([x,y],a)=>[x*a,y*a];
const ratio=(t,x,y)=>scale([x,-y],t/(x*x+y*y));
const norm=a=>Math.hypot(...a.flat());
const nodes=require("./voxeliter.cjs").quadrature;

function prepare(input) {
  const {glass_pupil:p,substrate_n:g,wavelength_nm:l}=input;
  if(!p||input.angle_deg!==undefined||input.incident_azimuth_deg!==undefined||
     input.incident_side!==undefined||input.direction!==undefined||
     typeof p.source!=="string"||!p.source.trim()||!(p.power_W>0&&Number.isFinite(p.power_W)))
    throw Error("glass pupil requires power and provenance without plane-wave settings");
  const reference=p.power_W/(l*1e-9/g)**2;
  if(!(reference>0&&Number.isFinite(reference))) throw Error("unresolved pupil power");
  const receive=input.collection?.receive;
  if(input.heat!==undefined||receive?.irradiance_W_m2!==undefined||
     input.collections?.some(c=>c?.receive?.irradiance_W_m2!==undefined))
    throw Error("glass pupil supplies the heat and port irradiance scale");
  return {...input,incident_side:"substrate",heat:{source:p.source,irradiance_W_m2:reference},
    ...(input.collections?{collections:input.collections.map(c=>c?.receive?
      {...c,receive:{...c.receive,irradiance_W_m2:reference}}:c)}:{}),
    ...(receive?{collection:{...input.collection,receive:{...receive,irradiance_W_m2:reference}}}:{})};
}

function focus(input,jones,k,m) {
  const {source,power_W,na,inner_na=0,origin_xy_nm=[0,0],radial=10,azimuth=16}=input.glass_pupil;
  const index=input.substrate_n;
  const stack=require("./focus_stack.cjs")(input,k,m);
  if(!(Number.isFinite(na)&&Number.isFinite(inner_na)&&0<=inner_na&&inner_na<na&&na<=index)||
      !Array.isArray(origin_xy_nm)||origin_xy_nm.length!==2||!origin_xy_nm.every(Number.isFinite)||
      !Number.isInteger(radial)||radial<4||radial>32||!Number.isInteger(azimuth)||azimuth<6||azimuth>48)
    throw Error("invalid glass annulus, reference point or quadrature");
  const mu=n=>Math.sqrt((index-n)*(index+n))/index;
  const low=mu(na),high=mu(inner_na),critical=Math.sqrt((m-1)*(m+1))/m;
  const omega=2*pi*(high-low);
  if(!(omega>1e-10)) throw Error("unresolved solid angle");
  const diagnostics={incident_side:"substrate",source,power_W,solid_angle_sr:omega,
    reference_W_m2:input.heat.irradiance_W_m2,origin_xy_nm,na,inner_na,
    radial:2*radial,azimuth:2*azimuth,supercritical_fraction:Math.max(0,Math.min(1,(critical-low)/(high-low))),
    radial_change:0,azimuth_change:0};

  const {profile_na:profile,vortex=0}=input.glass_pupil;
  if(!Number.isInteger(vortex)||Math.abs(vortex)*2>=azimuth)
    throw Error("resolve integer vortex charge with more azimuth nodes");
  if(profile!==undefined&&(!Array.isArray(profile)||profile.length<2||profile.length>32||
      profile.some((r,i)=>!Array.isArray(r)||r.length!==3||!r.every(Number.isFinite)||
        (i&&r[0]<=profile[i-1][0]))||profile[0][0]!==inner_na||profile.at(-1)[0]!==na))
    throw Error("profile_na requires ascending [NA,re,im] from inner to outer rim");
  const knots=(profile??[[inner_na,1,0],[na,1,0]]).map(([n,...a])=>({u:mu(n),a})).reverse();
  const segments=[];
  let total=0,supercritical=0;
  for(let i=1;i<knots.length;i++) {
    const {u:l,a}=knots[i-1],{u:h,a:b}=knots[i];
    if(!(h>l)) throw Error("unresolved profile spacing");
    const at=u=>add(scale(a,(h-u)/(h-l)),scale(b,(u-l)/(h-l)));
    // Simpson integrates |linear complex amplitude|^2 exactly.
    const integral=end=>(end-l)*(norm(a)**2+4*norm(at((l+end)/2))**2+norm(at(end))**2)/6;
    total+=integral(h);
    if(l<critical) supercritical+=integral(Math.min(critical,h));
    segments.push({l,h,at});
  }
  const rms=Math.sqrt(total/(high-low));
  if(!(rms>0&&Number.isFinite(1/rms)&&Number.isFinite(rms))) throw Error("invalid pupil norm");
  if(profile||vortex) Object.assign(diagnostics,{profile_rms:rms,vortex,supercritical_fraction:supercritical/total});
  function* rings(n,low,high) {
    for(const {l,h,at} of segments) {
      if(l>=high||h<=low) continue;
      yield* interval(n,Math.max(low,l),Math.min(high,h),at);
    }
  }
  function* interval(n,low,high,at) {
    for(const sign of [-1,1]) {
      const l=Math.sqrt(Math.max(0,sign*((sign>0?low:high)-critical)));
      const h=Math.sqrt(Math.max(0,sign*((sign>0?high:low)-critical)));
      if(h===l) continue;
      for(const {mu:u,weight} of nodes(n)) {
        const t=(l+h+(h-l)*u)/2,c=critical+sign*t*t,V=m*c;
        const q=m*Math.sqrt(Math.max(0,(1-c)*(1+c)));
        const z=m*t*Math.sqrt(c+critical),wr=sign>0?z:0,wi=sign<0?z:0;
        const ts=ratio(2*V,V+wr,wi),tp=ratio(2*m*V,V+m*m*wr,m*m*wi);
        const coefficients=stack?.at([wr,wi],[V,0],q)??{ts,tp};
        yield {V,q,wr,wi,...coefficients,envelope:profile?scale(at(c),1/rms):[1,0],area:weight*(h-l)*t};
      }
    }
  }
  function grid(n,count,shift) {
    const angles=Array.from({length:count},(_,j)=>{
      const phi=2*pi*(j+shift)/count,a=Math.cos(phi),b=Math.sin(phi);
      return {a,b,phi,p:add(scale(jones[0],a),scale(jones[1],b)),
        s:add(scale(jones[1],a),scale(jones[0],-b))};
    });
    const rows=[];
    for(const {V,q,wr,wi,ts,tp,bs,bp,rs,rp,area,envelope} of rings(n,low,high)) {
        const density=area*2*pi/count/Math.sqrt(m*omega);
        const waves=angles.map(({a,b,s,p,phi})=>{
          const f=mul(envelope,[Math.cos(vortex*phi),Math.sin(vortex*phi)]);
          s=mul(s,f);
          p=mul(p,f);
          const S=mul(ts,s),P=mul(tp,p),D=mul([wr,wi],P);
          return {a,b,s,p,S,P,field:[add(scale(D,a),scale(S,-b)),add(scale(D,b),scale(S,a)),scale(P,-q)]};
        });
        rows.push({waves,q,wr,wi,density,V,ts,tp,bs,bp,rs,rp});
    }
    const sample=([x,y,z])=>{
      const X=k*(x-origin_xy_nm[0]),Y=k*(y-origin_xy_nm[1]),Z=k*z;
      if(!(Math.hypot(X,Y)*na/(input.background_n??1)<32)) throw Error("excessive pupil phase span");
      const field=[[0,0],[0,0],[0,0]];
      for(const row of rows) {
        const f=row.density*Math.exp(-Z*row.wi);
        for(const wave of row.waves) {
          const phase=row.q*(X*wave.a+Y*wave.b)+Z*row.wr;
          const re=f*Math.cos(phase),im=f*Math.sin(phase);
          for(let j=0;j<3;j++) {
            const [a,b]=wave.field[j];
            field[j][0]+=re*a-im*b;
            field[j][1]+=re*b+im*a;
          }
        }
      }
      return field;
    };
    sample.glass=([x,y,z])=>{
      const distance=-z;
      const inside=distance<stack?.depth;
      z=inside?0:z+(stack?.depth??0);
      const X=k*(x-origin_xy_nm[0]),Y=k*(y-origin_xy_nm[1]),Z=k*z;
      if(!(Math.hypot(X,Y)*na/(input.background_n??1)<32&&Math.abs(Z)*m<=24))
        throw Error("excessive glass probe phase span");
      function component(up,magnetic=false) {
        let field=[[0,0],[0,0],[0,0]];
        for(const {waves,V,q,density,ts,tp,bs,bp,wr,wi} of rows) {
          const local=inside?stack.at([wr,wi],[V,0],q).inside(distance,true):null;
          const rs=bs??add(ts,[-1,0]),rp=bp??add([1,0],scale(tp,-1/m));
          for(const {a,b,s,p} of waves) {
            const angle=q*(X*a+Y*b)+(up?1:-1)*Z*V;
            const f=scale([Math.cos(angle),Math.sin(angle)],density);
            const S=mul(f,local?mul(local.s,s):up?s:mul(rs,s));
            const P=local?mul(f,p):scale(mul(f,up?p:mul(rp,p)),1/m);
            const D=local?mul(P,local.t):scale(P,V);
            const normal=local?scale(mul(P,local.normal),q):scale(P,up?-q:q);
            let values=[add(scale(D,a),scale(S,-b)),add(scale(D,b),scale(S,a)),normal];
            if(magnetic) {
              const R=mul(f,mul(local.current,s)),T=mul(local.h,P);
              values=[add(scale(R,-a),scale(T,-b)),add(scale(R,-b),scale(T,a)),scale(S,q)];
            }
            field=field.map((v,i)=>add(v,values[i]));
          }
        }
        return field;
      }
      if(inside) {
        let end=0;
        const support_layer=input.support_layers.findIndex(l=>(end+=l.thickness_nm)>distance);
        return {empty:component(true),empty_h:component(true,true),support_layer};
      }
      const incident=component(true),returning=component(false);
      return {incident,returning,empty:incident.map((v,i)=>add(v,returning[i]))};
    };
    // Integrate the two outgoing cross terms against empty-interface
    // amplitudes in glass solid angle. Only the incident pupil overlaps.
    sample.cross=(spectrum,[x,y])=>{
      const X=k*(origin_xy_nm[0]-x),Y=k*(origin_xy_nm[1]-y);
      let R=0,T=0,lower=0,upper=0;
      const abs2=([u,v])=>u*u+v*v;
      const overlap=(ref,out)=>ref[1]*out[0]-ref[0]*out[1];
      for(const {waves,q,wr,wi,density,V,ts,tp,bs,bp,rs:frontS,rp:frontP} of rows) {
        const rs=bs??add(ts,[-1,0]),rp=bp??add([1,0],scale(tp,-1/m));
        const W=[wr,wi];
        for(const {a,b,s,p,S,P} of waves) {
          const phi=q*(X*a+Y*b),shift=[Math.cos(phi),Math.sin(phi)];
          const beam=spectrum(W,q,a,b,wr>0);
          const weight=density*Math.sqrt(m/omega);
          const reflectedS=mul(rs,s),reflectedP=mul(rp,p);
          R+=weight*(abs2(reflectedS)+abs2(reflectedP));
          T+=weight*(wr/V)*(abs2(S)+abs2(P));
          const scaleFlux=2*(k**3*m/(2*pi))*m*density;
          lower+=scaleFlux*(overlap(reflectedS,mul(shift,mul(ts,beam.S)))+
                            overlap(reflectedP,mul(shift,mul(tp,beam.P))));
          if(wr>0) {
            const outS=add(beam.Su,frontS?mul(frontS,beam.S):scale(mul(rs,beam.S),-1));
            const outP=scale(add(beam.Pu,mul(frontP??rp,beam.P)),-1);
            upper+=scaleFlux*(overlap(S,mul(shift,outS))+overlap(P,mul(shift,outP)));
          }
        }
      }
      return {R,T,lower,upper};
    };
    return sample;
  }
  const full=grid(2*radial,2*azimuth,.5),r=grid(radial,2*azimuth,.5),a=grid(2*radial,azimuth,.125);
  const cache=new Map();
  function drive(site) {
    const key=site.join(",");
    if(!cache.has(key)) {
      const E=full(site);
      const change=f=>norm(f(site).map((v,i)=>add(v,scale(E[i],-1))))/Math.sqrt(omega);
      diagnostics.radial_change=Math.max(diagnostics.radial_change,change(r));
      diagnostics.azimuth_change=Math.max(diagnostics.azimuth_change,change(a));
      cache.set(key,E);
    }
    return cache.get(key);
  }
  function flux(spectrum,site,powers,absorption_nm2,work_nm2) {
    const base=full.cross(spectrum,site);
    const {R,T,lower,upper}=base;
    const change=f=>{
      const row=f.cross(spectrum,site);
      return power_W*Math.max(...Object.keys(row).map(key=>Math.abs(row[key]-base[key])));
    };
    const area=(k*m/(2*pi))**2;
    const reflected_W=power_W*(R+lower+area*(powers.ordinary_nm2+powers.supercritical_nm2));
    const transmitted_W=power_W*(T+upper+area*powers.upper_nm2);
    const absorbed_W=power_W*area*absorption_nm2;
    const output={reflected_W,transmitted_W,absorbed_W,empty_reflected_W:power_W*R,
      empty_transmitted_W:power_W*T,reflected_cross_W:power_W*lower,transmitted_cross_W:power_W*upper,
      radial_change_W:change(r),azimuth_change_W:change(a),
      empty_balance_W:power_W*(1-R-T),interference_error_W:power_W*(lower+upper+area*work_nm2),
      balance_error_W:power_W-reflected_W-transmitted_W-absorbed_W};
    if(powers.guided_nm2!==undefined) {
      output.guided_W=power_W*area*powers.guided_nm2;
      output.balance_error_W-=output.guided_W;
    }
    if(!Object.values(output).every(Number.isFinite)) throw Error("nonfinite glass flux");
    return output;
  }
  function receive(port,project,tol) {
    const {receive:r,span_deg,azimuth_deg}=port;
    const x=k*(r.origin_xy_nm[0]-origin_xy_nm[0]),y=k*(r.origin_xy_nm[1]-origin_xy_nm[1]);
    const lo=Math.max(port.inner_na,inner_na),hi=Math.min(port.na,na);
    const top=port.side==="upper";
    const span=span_deg*pi/180;
    function integrate(n,count,shift) {
      if(lo>=hi) return [0,0];
      const angles=span_deg===360?Array.from({length:count},(_,i)=>({
        mu:2*(i+shift)/count-1,weight:2/count})):nodes(count);
      const waves=angles.map(({mu,weight})=>{
        const phi=azimuth_deg*pi/180+span*mu/2;
        const a=Math.cos(phi),b=Math.sin(phi);
        return {a,b,angle:phi,weight:weight*span/2,p:add(scale(jones[0],a),scale(jones[1],b)),
          s:add(scale(jones[1],a),scale(jones[0],-b))};
      });
      let sum=[0,0];
      for(const {ts,tp,bs,bp,area,q,envelope} of rings(n,mu(hi),mu(lo))) {
        const A=top?scale(ts,Math.sqrt(m)):bs??add(ts,[-1,0]);
        const B=top?scale(tp,Math.sqrt(m)):bp??add([1,0],scale(tp,-1/m));
        for(const {a,b,weight,p,s,angle} of waves) {
          const phi=q*(a*x+b*y),S=mul(A,s),P=mul(B,p);
          const f=mul(envelope,[Math.cos(vortex*angle),Math.sin(vortex*angle)]);
          const v=mul(f,project(add(scale(P,a),scale(S,-b)),add(scale(P,b),scale(S,a))));
          // -i times outgoing angular spectrum, in the receiver's far-field gauge.
          sum=add(sum,scale(mul(v,[Math.sin(phi),-Math.cos(phi)]),weight*area));
        }
      }
      return scale(sum,Math.sqrt(power_W/(omega*r.solid_angle_sr)));
    }
    const empty=integrate(2*radial,2*azimuth,.5);
    const change=row=>Math.hypot(row[0]-empty[0],row[1]-empty[1]);
    const delta=Math.max(change(integrate(radial,2*azimuth,.5)),change(integrate(2*radial,azimuth,.125)));
    const signal=add(empty,r.signal_sqrt_W);
    const abs2=([x,y])=>x*x+y*y;
    const frames=r.phase_rad.map(t=>{
      const ref=mul(r.reference_sqrt_W,[Math.cos(t),Math.sin(t)]);
      return {phase_rad:t,plus_W:abs2(add(signal,ref))/2,minus_W:abs2(add(signal,scale(ref,-1)))/2,
        balanced_W:2*(ref[0]*signal[0]+ref[1]*signal[1])};
    });
    const error=delta+Math.sqrt(input.heat.irradiance_W_m2)*1e-9*
      Math.max(r.diagnostics.radial_nm,r.diagnostics.azimuth_nm);
    const difference=2*(empty[0]*r.signal_sqrt_W[0]+empty[1]*r.signal_sqrt_W[1]);
    if(![error,difference,abs2(signal),...frames.flatMap(Object.values)].every(Number.isFinite))
      throw Error("nonfinite coherent receiver");
    const status=r.status!=="computed"?"source_unresolved":
      error>tol*Math.sqrt(power_W)?"quadrature_unresolved":"computed";
    return {status,empty_sqrt_W:empty,signal_sqrt_W:signal,signal_W:abs2(signal),
      empty_W:abs2(empty),scattered_W:r.signal_W,interference_W:difference,
      change_W:difference+r.signal_W,amplitude_change_sqrt_W:error,frames};
  }
  function glass(site) {
    const fields=full.glass(site);
    function change(other) {
      const row=other.glass(site);
      return Math.max(...Object.keys(row).filter(key=>key!=="support_layer").map(key=>
        norm(row[key].map((v,i)=>add(v,scale(fields[key][i],-1))))/Math.sqrt(omega)));
    }
    diagnostics.radial_change=Math.max(diagnostics.radial_change,change(r));
    diagnostics.azimuth_change=Math.max(diagnostics.azimuth_change,change(a));
    return fields;
  }
  return {drive,diagnostics,flux,receive,glass,stack};
}
module.exports={prepare,focus};
