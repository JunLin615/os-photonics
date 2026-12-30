'use strict';

const multiport = require('./multiport.cjs');
const array = (n,f) => Array.from({length:n},(_,i) => f(i));
const named = s => typeof s==='string' && s.trim().length>0;
const vector = (x,n,test) => Array.isArray(x) && x.length===n && x.every(test);
const complex = x => vector(x,2,Number.isFinite);
const zero = [0,0];
const unit = (i,j) => [Number(i===j),0];
const add = ([a,b],[c,d]) => [a+c,b+d];
const sub = ([a,b],[c,d]) => [a-c,b-d];
const mul = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c];
const abs = z => Math.hypot(...z);
const norm = v => Math.max(...v.map(abs));
const inf = M => Math.max(...M.map(row => row.reduce((s,z) => s+abs(z),0)));
const power = v => v.reduce((s,[a,b]) => s+a*a+b*b,0);
const apply = (M,v) => M.map(row => row.reduce((s,z,i) => add(s,mul(z,v[i])),zero));

// Eliminate [A | B | I] with partial pivoting. The extra identity block
// gives the inverse infinity norm without using the driven response as a proxy.
function eliminate(A,B,floor) {
  const n=A.length, m=B[0].length;
  const rows=A.map((r,i) => r.concat(B[i],array(n,j => unit(i,j))));
  for (let k=0;k<n;k++) {
    let p=k;
    for (let i=k+1;i<n;i++) if (abs(rows[i][k])>abs(rows[p][k])) p=i;
    [rows[p],rows[k]]=[rows[k],rows[p]];
    const pivot=rows[k][k], size=abs(pivot);
    if (!(size>floor)) return null;
    const factor=[pivot[0]/size/size,-pivot[1]/size/size];
    for (let j=k+1;j<rows[k].length;j++) rows[k][j]=mul(rows[k][j],factor);
    for (let i=0;i<n;i++) if (i!==k) {
      const v=rows[i][k];
      for (let j=k+1;j<rows[i].length;j++) rows[i][j]=sub(rows[i][j],mul(v,rows[k][j]));
    }
  }
  return {response:rows.map(row => row.slice(n,n+m)),inverse:rows.map(row => row.slice(n+m))};
}

module.exports = function circuit(input) {
  const {components,links,wavelength_nm,tolerance=1e-10}=input;
  if (!Number.isFinite(wavelength_nm) || wavelength_nm<=0 || !Array.isArray(components) ||
      !components.length || !Array.isArray(links) || !links.length ||
      !Number.isFinite(tolerance) || tolerance<0) throw new TypeError('need components, links and wavelength');
  if (input.power_operators!==undefined && typeof input.power_operators!=='boolean')
    throw new TypeError('power_operators must be boolean');
  const labels=[], planes=[], blocks=[];
  for (const c of components) {
    const n=c?.channels?.length;
    if (!named(c?.source) || !n || !vector(c.channels,n,named) ||
        !vector(c.reference_planes_nm,n,Number.isFinite) ||
        !vector(c.S,n,row => vector(row,n,complex)) || labels.length+n>64 ||
        (c.wavelength_nm!==undefined && c.wavelength_nm!==wavelength_nm))
      throw new TypeError('invalid power-wave component, wavelength or channel count');
    blocks.push(array(n,i => labels.length+i));
    labels.push(...c.channels);
    planes.push(...c.reference_planes_nm);
  }
  const N=labels.length;
  if (new Set(labels).size!==N) throw new TypeError('use globally distinct channel labels');
  const T=array(N,() => array(N,() => zero));
  blocks.forEach((indices,k) => indices.forEach((i,u) =>
    indices.forEach((j,v) => { T[i][j]=components[k].S[u][v]; })));

  const inside=[], mate=[], factor=[];
  for (const link of links) {
    if (!named(link?.source) || !vector(link.channels,2,named) || !complex(link.through) ||
        abs(link.through)>1+16*Number.EPSILON ||
        (link.wavelength_nm!==undefined && link.wavelength_nm!==wavelength_nm))
      throw new TypeError('require a sourced reciprocal passive link at this wavelength');
    const [a,b]=link.channels.map(s => labels.indexOf(s));
    if (a<0 || b<0 || a===b || inside.includes(a) || inside.includes(b))
      throw new RangeError('unknown, repeated or self-paired channel');
    inside.push(a,b);
    mate.push(b,a);
    factor.push(link.through,link.through);
  }
  const outside=array(N,i => i).filter(i => !inside.includes(i));
  const m=outside.length, n=inside.length;
  const incident=input.incident ?? array(m,i => unit(i,0));
  if (!m || m>32 || !vector(incident,m,complex) || !Number.isFinite(power(incident)))
    throw new RangeError('need 1..32 exposed channels and finite incident waves');
  const channels=outside.map(i => labels[i]);
  const C=mate.map((j,i) => T[j].map(z => mul(factor[i],z)));
  const A=C.map((row,i) => inside.map((j,k) => sub(unit(i,k),row[j])));
  const B=C.map(row => outside.map(j => row[j]));
  const floor=64*n*Number.EPSILON*(1+inf(C));
  const info={method:'paired-power-wave-elimination',wavelength_nm,channels,
    reference_planes_nm:outside.map(i => planes[i]),internal_channels:inside.map(i => labels[i]),
    internal_planes_nm:inside.map(i => planes[i]),sources:components.map(c => c.source),links,
    resolution_floor:floor};
  const solved=eliminate(A,B,floor);
  if (!solved || !(floor*inf(solved.inverse)<1))
    return {...info,status:'unresolved',S:null,condition_inf:null,internal:null};
  const {response,inverse}=solved;
  const inverse_gain_inf=inf(inverse), condition_inf=inf(A)*inverse_gain_inf;
  const S=outside.map(i => outside.map((j,l) =>
    inside.reduce((s,k,t) => add(s,mul(T[i][k],response[t][l])),T[i][j])));
  const trials=channels.map((_,j) => ({incident:array(m,i => unit(i,j)),outgoing:S.map(row => row[j])}));
  const {passive,reciprocal,unitary,max_power_gain,unitarity_error,reciprocity_error}=
    multiport({channels,source:'circuit',wavelength_nm,trials,tolerance});

  // Rebuild every component wave from the solution. Evaluate link equations
  // independently of the elimination for basis columns and actual excitation.
  function evaluate(drive) {
    const a=array(N,() => zero);
    outside.forEach((j,k) => { a[j]=drive[k]; });
    apply(response,drive).forEach((z,k) => { a[inside[k]]=z; });
    const b=apply(T,a);
    const returned=mate.map((j,i) => mul(factor[i],b[j]));
    const error=norm(inside.map((j,i) => sub(a[j],returned[i])));
    const denominator=norm(inside.map(j => a[j]))+norm(returned);
    return {a,b,error,relative:denominator===0 ? 0 : error/denominator};
  }
  const {a,b,error,relative}=evaluate(incident);
  const outgoing=outside.map(j => b[j]);
  const internal=inside.map(j => ({channel:labels[j],incident:a[j],outgoing:b[j],
    incident_W_m:power([a[j]]),outgoing_W_m:power([b[j]])}));
  const component_deficits_W_m=blocks.map(ids => power(ids.map(i => a[i]))-power(ids.map(i => b[i])));
  const link_losses_W_m=links.map((link,i) =>
    (1-power([link.through]))*power([b[inside[2*i]],b[inside[2*i+1]]]));
  const balance_error_W_m=power(incident)-power(outgoing)-
    component_deficits_W_m.concat(link_losses_W_m).reduce((s,x) => s+x,0);
  const basis=trials.map(t => evaluate(t.incident));
  const basis_residuals=basis.map(t => t.error);
  // For each location, pull its directional power difference back to
  // the external incident basis. Preserve cross terms between drives.
  function operators() {
    const gram=(ids,wave,i,j) => ids.reduce((sum,k) => {
      const [x,y]=basis[i][wave][k];
      return add(sum,mul([x,-y],basis[j][wave][k]));
    },zero);
    const matrix=f => array(m,i => array(m,j => f(i,j)));
    const deficit=ids => matrix((i,j) => sub(gram(ids,'a',i,j),gram(ids,'b',i,j)));
    const component_deficits=blocks.map(deficit);
    const link_losses=links.map((link,k) => {
      const ids=inside.slice(2*k,2*k+2);
      const weight=[1-power([link.through]),0];
      return matrix((i,j) => mul(weight,gram(ids,'b',i,j)));
    });
    // Check the matrix balance for every coherent input, including
    // off-diagonal terms that disappear under separate basis drives.
    const external_deficit=deficit(outside);
    const parts=component_deficits.concat(link_losses);
    const balance_error_inf=inf(matrix((i,j) => parts.reduce(
      (r,M) => sub(r,M[i][j]),external_deficit[i][j])));
    if (!Number.isFinite(balance_error_inf)) throw new RangeError('nonfinite power operators');
    return {component_deficits,link_losses,external_deficit,balance_error_inf};
  }
  if (![balance_error_W_m,condition_inf,error,relative,...basis_residuals].every(Number.isFinite))
    throw new RangeError('unresolved power or feedback residual');
  return {...info,status:'solved',S,passive,reciprocal,unitary,max_power_gain,tolerance,
    unitarity_error,reciprocity_error,inverse_gain_inf,condition_inf,
    incident,outgoing,internal,component_deficits_W_m,link_losses_W_m,balance_error_W_m,
    ...(input.power_operators ? {power_operators:operators()} : {}),
    basis_residuals,feedback_residual:error,relative_residual:relative};
};
