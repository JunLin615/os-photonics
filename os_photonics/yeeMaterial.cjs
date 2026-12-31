'use strict'

// Lorentz coordinates P/epsilon0 and J = dt d(P/epsilon0)/dt.
// A trapezoidal oscillator sees 2 tan(omega dt / 2) / dt in place of omega.
const {lorentzTerm}=require('./materials.cjs')
const Z0=376.730313668, pi=Math.PI

function response({n,sigma_S_m,lorentz=[]},w,om) {
  const effective=om ? w*om/Math.tan(om) : w
  let real=n*n, sigma=sigma_S_m
  for (const term of lorentz) {
    const [r,i]=lorentzTerm(term,effective)
    real+=r
    sigma+=2*pi*i/(Z0*effective*1e-9)
  }
  if (![real,sigma].every(Number.isFinite)) throw new RangeError('Invalid Lorentz response')
  return {real,sigma}
}

function material({n,sigma_S_m=0,lorentz=[]}={},w,h) {
  if (!Number.isFinite(n) || n<1 || !Number.isFinite(sigma_S_m) || sigma_S_m<0 ||
      !Array.isArray(lorentz))
    throw new RangeError('Require background n>=1, nonnegative conductivity and optional Lorentz list')
  const m={n,sigma_S_m,lorentz}
  const {real,sigma}=response(m,w,0)
  const im=Z0*sigma*w*1e-9/(2*pi)
  const a=Math.sqrt((Math.abs(real)+Math.hypot(real,im))/2)
  const index=real>=0 ? [a,im/(2*a)] : [im/(2*a),a]
  if (!(w>=8*h*Math.max(n,Math.hypot(...index)))) throw new RangeError('Resolve shortest wavelength')
  return {...m,index}
}

// For each pole, Javg = free + drive Eavg. Eliminate drive locally
// in Ampere's update, then subtract free before advancing P and J.
function poles(terms,step,weight) {
  return terms.map(([strength,resonance,gamma])=>{
    const u=2*pi*step/resonance, spring=u*u/2
    const inv=1/(1+gamma*u/2+spring/2), drive=weight*strength*spring*inv
    if (!(drive>0 && Number.isFinite(drive))) throw new RangeError('Unresolved oscillator coefficients')
    return {spring,inv,drive,P:0,J:0,Pi:0,Ji:0}
  })
}
function advance(sites,field,imag) {
  for (const site of sites) {
    const {i,scale,terms}=site
    let free=0, freei=0
    for (const t of terms) {
      free+=(t.J-t.spring*t.P)*t.inv
      if (imag) freei+=(t.Ji-t.spring*t.Pi)*t.inv
    }
    field[i]-=free*scale
    const avg=(site.old+field[i])/2
    site.old=field[i]
    let avgi=0
    if (imag) {
      imag[i]-=freei*scale
      avgi=(site.oldi+imag[i])/2
      site.oldi=imag[i]
    }
    for (const t of terms) {
      const j=(t.J-t.spring*t.P)*t.inv+t.drive*avg
      t.P+=j
      t.J=2*j-t.J
      if (imag) {
        const ji=(t.Ji-t.spring*t.Pi)*t.inv+t.drive*avgi
        t.Pi+=ji
        t.Ji=2*ji-t.Ji
      }
    }
  }
}
module.exports={response,material,poles,advance}
