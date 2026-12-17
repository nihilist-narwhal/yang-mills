// Run with node check_strip.js. Independent numerical diagnostics for E22.
// No external packages. The sign-augmentation bound is proved in the note.
function checks(){
  const pi=Math.PI
  const v=c=>Math.sqrt(c/(4+c))
  const sq=x=>x*x
  const sum=a=>a.reduce((s,x)=>s+x,0)
  const dot=(a,b)=>sum(a.map((x,i)=>x*b[i]))
  const norm2=a=>dot(a,a)
  const range=n=>Array.from({length:n},(_,i)=>i)
  function assert(ok){if(!ok) throw Error("diagnostic")}
  // In the sine basis the constant vector overlaps only odd modes.
  // Squared overlaps are 2 cot^2(k pi/(2n+2))/(n+1).
  const rows=[2,3,4,8,16,32,64,128,256,512,1024,8192].map(n=>{
    const modes=range(n).map(i=>{
      const a=(i+1)*pi/(n+1)
      const c=4-2*Math.cos(a)
      return {v:v(c), weight:i%2===0 ? 2/(n+1)/sq(Math.tan(a/2)):0}
    })
    assert(Math.abs(sum(modes.map(m=>m.weight))-n)<n*1e-10)
    const perimeter=sq(modes[0].weight*modes[0].v/sum(modes.map(m=>m.weight*m.v)))
    const linear=sq(modes[0].v)/sum(modes.map(m=>sq(m.v)))
    // Best linear combination of all the individual squared lengths.
    let optimum
    if(n<=128) {
      const U=range(n).map(i=>range(n).map(k=>Math.sqrt(2/(n+1))*Math.sin((i+1)*(k+1)*pi/(n+1))))
      const A=U.map(row=>U.map(col=>sq(sum(row.map((u,k)=>u*col[k]*modes[k].v)))))
      const b=U.map(row=>modes[0].v*sq(row[0]))
      const y=b.slice()
      for(let i=0;i<n;i++){
        assert(A[i][i]>0)
        const d=Math.sqrt(A[i][i])
        for(let j=i+1;j<n;j++) A[j][i]/=d
        y[i]/=d
        for(let j=i+1;j<n;j++){
          y[j]-=A[j][i]*y[i]
          for(let k=i+1;k<=j;k++)A[j][k]-=A[j][i]*A[k][i]
        }
      }
      optimum=norm2(y)
      assert(optimum+1e-10>=linear && optimum<=1+1e-10)
    }
    return {n,perimeter,linear,optimum}
  })
  assert(Math.abs(rows[0].perimeter-1)<1e-12)
  assert(Math.abs(rows.at(-1).perimeter-64/pi**4)<.0003)
  // Reconstruct a full Gram matrix from interval readings of length <=4.
  let seed=11117
  const random=()=>((seed=Math.imul(1664525,seed)+1013904223>>>0)/2**32)
  const n=12, X=range(n).map(()=>range(3).map(()=>2*random()-1))
  const G=range(n).map(()=>Array(n).fill(NaN))
  function interval(i,j){
    assert(j-i<4)
    if(j<i)return 0
    return norm2(range(3).map(k=>sum(X.slice(i,j+1).map(x=>x[k]))))
  }
  const det=m=>m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1])-
    m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])+
    m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0])
  for(let j=0;j<n;j++){
    G[j][j]=interval(j,j)
    for(let i=Math.max(0,j-3);i<j;i++)G[i][j]=G[j][i]=
      (interval(i,j)-interval(i+1,j)-interval(i,j-1)+interval(i+1,j-1))/2
    if(j<4)continue
    const I=[j-3,j-2,j-1], M=I.map(i=>I.map(k=>G[i][k]))
    const c=I.map(k=>det(I.map(i=>I.map(l=>l===k?G[i][j]:G[i][l])))/det(M))
    for(let i=0;i<j-3;i++)G[i][j]=G[j][i]=dot(c,I.map(k=>G[i][k]))
  }
  const error=Math.max(...G.flatMap((row,i)=>row.map((a,j)=>Math.abs(a-dot(X[i],X[j])))))
  assert(error<1e-6)
  return {rows,error,perimeterLimit:64/pi**4}
}
console.log(JSON.stringify(checks(),null,2))
