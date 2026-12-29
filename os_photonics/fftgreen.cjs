'use strict'

// Interleaved complex radix-two transforms. The three passes stride
// over x, y, z in the same x-fastest buffer. No periodic image sources.
function fft(buffer,dims,inverse=false) {
  let stride=2
  for(const length of dims) {
    const span=length*stride
    for(let i=1,j=0;i<length;i++) {
      let mask=length>>1
      while(j&mask) {j^=mask;mask>>=1}
      j^=mask
      if(j<=i) continue
      for(let offset=0;offset<buffer.length;offset+=span)
        for(let a=offset+i*stride;a<offset+(i+1)*stride;a++) {
          const b=a+(j-i)*stride,t=buffer[a]
          buffer[a]=buffer[b]
          buffer[b]=t
        }
    }
    for(let step=1;step<length;step*=2) {
      const jump=step*stride
      for(let j=0;j<step;j++) {
        const angle=(inverse?1:-1)*Math.PI*j/step
        const x=Math.cos(angle),y=Math.sin(angle)
        for(let o=j*stride;o<buffer.length;o+=2*jump)
          for(let a=o;a<o+stride;a+=2) {
            const b=a+jump
            const u=x*buffer[b]-y*buffer[b+1],v=y*buffer[b]+x*buffer[b+1]
            buffer[b]=buffer[a]-u
            buffer[b+1]=buffer[a+1]-v
            buffer[a]+=u
            buffer[a+1]+=v
          }
      }
    }
    stride=span
  }
  if(inverse) for(let j=0;j<buffer.length;j++) buffer[j]/=buffer.length/2
}

module.exports=function fftGreen(sites,kd,budget) {
  const axes=[0,1,2]
  const low=axes.map(a=>Math.min(...sites.map(s=>s.ijk[a])))
  const ext=axes.map(a=>Math.max(...sites.map(s=>s.ijk[a]))-low[a]+1)
  const dims=ext.map(n=>2**Math.ceil(Math.log2(2*n-1)))
  const size=dims.reduce((a,b)=>a*b,1)
  Object.assign(budget,{fft_shape:dims,fft_bytes:9*16*size,
    fft_transforms_per_matvec:6,fft_setup_transforms:6,pairs_per_matvec:0})
  if(size>262144) return null
  const [nx,ny]=dims
  const index=(x,y,z)=>2*(x+nx*(y+ny*z))
  const offsets=sites.map(({ijk})=>index(...ijk.map((v,a)=>v-low[a])))
  const blank=()=>new Float64Array(2*size)
  const G=Array.from({length:6},blank)
  // Embed signed displacements modulo the padded lengths. Every
  // physically occupied source-target displacement has a unique index.
  for(let z=1-ext[2];z<ext[2];z++) for(let y=1-ext[1];y<ext[1];y++)
    for(let x=1-ext[0];x<ext[0];x++) {
      if(!x&&!y&&!z) continue
      const d=[x,y,z],r=Math.hypot(x,y,z),t=kd*r
      const off=index(...d.map((v,a)=>v<0?v+dims[a]:v))
      const c=Math.cos(t)/r**3,s=Math.sin(t)/r**3
      let j=0
      for(let a=0;a<3;a++) for(let b=a;b<3;b++) {
        const q=d[a]*d[b]/(r*r)
        const re=(a===b?t*t-1:0)+(3-t*t)*q
        const im=(a===b?t:0)-3*t*q
        G[j][off]=re*c-im*s
        G[j++][off+1]=re*s+im*c
      }
    }
  G.forEach(g=>fft(g,dims))
  const vectors=axes.map(blank)
  const component=[[0,1,2],[1,3,4],[2,4,5]]
  const re=[0,0,0],im=[0,0,0]
  return E=>{
    for(let a=0;a<3;a++) {
      const v=vectors[a]
      v.fill(0)
      for(let i=0;i<sites.length;i++) {
        const alpha=sites[i].alpha,j=6*i+2*a,o=offsets[i]
        v[o]=alpha[0]*E[j]-alpha[1]*E[j+1]
        v[o+1]=alpha[0]*E[j+1]+alpha[1]*E[j]
      }
      fft(v,dims)
    }
    for(let o=0;o<2*size;o+=2) {
      for(let a=0;a<3;a++) {
        let u=0,v=0
        for(let b=0;b<3;b++) {
          const g=G[component[a][b]],p=vectors[b]
          u+=g[o]*p[o]-g[o+1]*p[o+1]
          v+=g[o]*p[o+1]+g[o+1]*p[o]
        }
        re[a]=u; im[a]=v
      }
      for(let a=0;a<3;a++) {
        vectors[a][o]=re[a]
        vectors[a][o+1]=im[a]
      }
    }
    const out=E.slice()
    for(let a=0;a<3;a++) {
      const v=vectors[a]
      fft(v,dims,true)
      for(let i=0;i<sites.length;i++) {
        const j=6*i+2*a,o=offsets[i]
        out[j]-=v[o]
        out[j+1]-=v[o+1]
      }
    }
    return out
  }
}
