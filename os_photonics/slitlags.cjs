"use strict"
// Linear correlation of tangential E=a/p and H=a*p. Twice the
// real cross spectrum combines both flux terms for positive lags.
module.exports=function plan(n){
  let N=1
  while(N<2*n-1)N*=2
  const vec=()=>new Float64Array(N)
  const er=vec(),ei=vec(),hr=vec(),hi=vec(),co=vec(),si=vec()
  const rev=new Int32Array(N)
  for(let j=1;j<N;j++)rev[j]=(rev[j>>1]>>1)+(j&1)*N/2
  for(let j=0;j<N/2;j++){
    co[j]=Math.cos(2*Math.PI*j/N)
    si[j]=Math.sin(2*Math.PI*j/N)
  }
  function fft(r,i,sign){
    for(let j=0;j<N;j++){
      const k=rev[j]
      if(k>j){
        const x=r[j],y=i[j]
        r[j]=r[k];i[j]=i[k];r[k]=x;i[k]=y
      }
    }
    for(let m=1;m<N;m*=2){
      const step=N/(2*m)
      for(let j=0;j<m;j++){
        const c=co[j*step],s=sign*si[j*step]
        for(let k=j;k<N;k+=2*m){
          const l=k+m
          const x=c*r[l]-s*i[l],y=c*i[l]+s*r[l]
          r[l]=r[k]-x;i[l]=i[k]-y
          r[k]+=x;i[k]+=y
        }
      }
    }
  }
  return rows=>{
    er.fill(0);ei.fill(0);hr.fill(0);hi.fill(0)
    for(let j=0;j<n;j++){
      const [x,y,p]=rows[j]
      er[j]=x/p;ei[j]=y/p;hr[j]=x*p;hi[j]=y*p
    }
    fft(er,ei,-1);fft(hr,hi,-1)
    for(let j=0;j<N;j++){
      er[j]=2*(er[j]*hr[j]+ei[j]*hi[j])/N
      ei[j]=0
    }
    fft(er,ei,1)
    er[0]*=.5;ei[0]=0
    return [er,ei]
  }
}
