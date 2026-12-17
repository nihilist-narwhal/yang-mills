// Wilson transfer on two SU(2) squares. Run with node check_loop_witness.js.
// The space includes the relative orientation. Numerical projection tests
// only. The exact electric intervals are in a separate check.
function spin(b,n) {
 const r=[0,1];let t=0
 for(let i=Math.max(180,Math.ceil(4*b),3*n);i>=2;i--){
   t=1/(2*i/b+t)
   if(i<=2*n)r[i]=t
 }
 for(let i=2;i<r.length;i++)r[i]*=r[i-1]
 return r
}
function basis(n){
 const states=[], at=new Map()
 for(let i=1;i<=n;i++)for(let j=1;j<=n;j++)
   for(let a=Math.abs(i-j)+1;a<i+j;a+=2){
     at.set([a,i,j].join(),states.length); states.push([a,i,j])
   }
 return {states,at}
}
function mat(n,m=n){return Array.from({length:n},()=>new Float64Array(m))}
function loop(states,at,id){
 const n=states.length, A=mat(n)
 for(let l=0;l<n;l++){
   const [a,i,j]=states[l], ar=[[a,i,j],[a,j,i],[i,j,a]][id]
   const [u,v,w]=ar
   for(let b of [u-1,u+1])for(let k of [v-1,v+1]){
     const r=at.get([[b,k,w],[b,w,k],[w,b,k]][id].join())
     if(r===undefined) continue
     const d=u===1 ? 0: (u*u+v*v-w*w-1)/(2*(u*u-1))
     const p=((v+1)/2+d*(b*b-u*u-3)/4)/v
     A[l][r]=Math.sqrt(v*b/(k*u))*(k===v+1?p:1-p)
   }
 }
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)
  if(A[i][j]<-1e-12||Math.abs(A[i][j]-A[j][i])>1e-11)throw Error("recoupling")
 return A
}
function mul(A,B){
 const n=A.length, m=B[0].length, C=mat(n,m)
 for(let i=0;i<n;i++)for(let k=0;k<B.length;k++){
   const z=A[i][k];if(!z)continue
   const x=C[i], y=B[k]
   for(let j=0;j<m;j++)x[j]+=z*y[j]
 }
 return C
}
function tr(A){return A.reduce((s,r,i)=>s+r[i],0)}
function pair(A,B){
 let s=0
 for(let i=0;i<A.length;i++)for(let j=0;j<A.length;j++)s+=A[i][j]*B[j][i]
 return s
}
function compute(beta,mag,s,n){
 const {states,at}=basis(n), N=states.length
 const big=basis(n+1), ids=states.map(s=>big.at.get(s.join()))
 const ext=[0,1,2].map(i=>loop(big.states,big.at,i))
 const U=ext.map(A=>ids.map(i=>Float64Array.from(ids.map(j=>A[i][j]))))
 const r=spin(beta,n)
 const h=states.map(([a,i,j])=>r[a]*(r[i]*r[j])**3)
 // Symmetric transfer M H M with M=exp(mag*(chi1+chi2)/4).
 // Scale M by exp(-mag). Project multiplication operators first.
 const m=mat(N); for(let i=0;i<N;i++)m[i][i]=Math.exp(-mag)
 let term=m.map(x=>x.slice())
 if(mag>0){
   const G=U[0].map((row,i)=>row.map((v,j)=>mag*(v+U[1][i][j])/4))
   for(let l=1;l<100;l++){
    term=mul(G,term)
    for(let i=0;i<N;i++)for(let j=0;j<N;j++)m[i][j]+=(term[i][j]/=l)
    if(l>mag+10 && tr(term)<1e-16 && l%2===0)break
   }
 }
 const T=mul(m.map(row=>row.map((x,i)=>x*h[i])),m)
 const rescale=X=>{const c=X[0][0];return X.map(row=>row.map(v=>v/c))}
 let K=rescale(T)
 for(let k=1;k<s/2;k++)K=rescale(mul(T,K))
 const R=mul(K,K),z=tr(R),D=1-pair(R,R)/(z*z)
 if(!(D>0))throw Error("precision")
 const mean=U.map(A=>pair(R,A)/z)
 const F=U.map((A,i)=>A.map((row,j)=>row.map((x,k)=>x-(j===k?mean[i]:0))))
 const KF=F.map(A=>mul(K,A))
 const C=mat(3), G=mat(3), L=mat(3)
 for(let i=0;i<3;i++)for(let j=0;j<=i;j++){
   // Second moments use ONE extra shell between the two characters.
   const B=mat(N)
   for(let l=0;l<N;l++)for(let k=0;k<N;k++){
      const a=ext[i][ids[l]], b=ext[j][ids[k]]
      let z=0
      for(let e=0;e<a.length;e++) z+=a[e]*b[e]
      B[l][k]=z-mean[i]*U[j][l][k]-mean[j]*U[i][l][k]+(k===l?mean[i]*mean[j]:0)
   }
   const KB=mul(K,B)
   C[i][j]=C[j][i]=pair(KF[i],KF[j])/z
   G[i][j]=G[j][i]=pair(R,B)/z
   L[i][j]=L[j][i]=pair(KB,KB)/z
 }
 function witness(W){
   let p=0,q=0
   for(let i=0;i<3;i++){
     p+=W[i]*C[i][i]
     for(let j=0;j<3;j++)
       q+=W[i]*W[j]*(L[i][j]+G[i][j]**2+C[i][i]*C[j][j]+C[i][j]**2)
   }
   return p*p/q
 }
 let best=0,coeff=0
 for(let k=-200;k<=400;k++){
    let v=witness([1,1,k/100])
    if(v>best){best=v;coeff=k/100}
 }
 const local=witness([1,1,0]),per=witness([0,0,1])
 if(Math.max(local,per,best)>D+1e-10)throw Error("witness")
 return {beta,mag,s,n,N,D,local:local/D,per:per/D,best:best/D,coeff,mean:mean[0]}
}
function study(){
 return [[16,0,14,5],[4,4,2,6],[4,4,2,8],[8,8,4,6],[8,8,4,8]].map(a=>compute(...a))
}
console.log(JSON.stringify(study(),null,2))
