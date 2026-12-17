// Run with node check_cube.js. The aspect checks use BigInt bounds.
// Other outputs are numerical diagnostics, not interval estimates.
function cube(){
  const pi=Math.PI
  const v=x=>Math.sqrt(x/(4+x))
  function sharp(n){
    const m=n+1, modes=[]
    for(let k=1;k<=n;k+=2){
      const a=pi*k/(2*m)
      modes.push({l:4*Math.sin(a)**2,w:2/m/Math.tan(a)**2})
    }
    let sum=0
    for(const x of modes) for(const y of modes) sum+=x.w*y.w*v(x.l+y.l)
    const f=(modes[0].w**2*v(2*modes[0].l)/sum)**2
    return [n,f,f*Math.log(n)**2]
  }
  function periodicTime(c){
    const modes=[]
    for(let i=0;i<=18;i++)for(let j=0;j<=18;j++)for(let k=0;k<=18;k++){
      const mult=+(i>0)+(j>0)+(k>0)-1
      if(mult>0)modes.push([mult,Math.exp(-pi*c*Math.sqrt(i*i+j*j+k*k))])
    }
    function Z(q,N){
      let sum=0
      for(let i=0;i<N;i++){
        const x=Math.cos(pi*(i+.5)/N)
        let log=0
        for(const [a,y] of modes){
          const t=q===1?y:y*y
          log-=a*(Math.log1p(-t)+Math.log1p(t*t-2*t*x))
        }
        sum+=(1-x)*Math.exp(log)/N
      }
      return sum
    }
    const defect=N=>1-Z(2,N)/Z(1,N)**2
    const val=defect(48)
    if(Math.abs(val-defect(96))>1e-11)throw Error("quadrature")
    return [c,val]
  }
  // At c=1 bound S by .054 using pi>3.14, floor(1000 sqrt(k)),
  // and the finite positive Taylor sum for exp(x).
  const scale=10n**15n
  let bound=0n
  for(let i=0;i<=8;i++)for(let j=0;j<=8;j++)for(let k=0;k<=8;k++){
    const mult=+(i>0)+(j>0)+(k>0)-1
    if(mult<=0)continue
    const r=i*i+j*j+k*k
    const u=BigInt(Math.floor(1000*Math.sqrt(r)))
    if(u*u>1000000n*BigInt(r))throw Error("floor")
    let term=scale, partial=scale
    for(let l=1n;l<=60n;l++){
      term=term*314n*u/(100000n*l)
      partial+=term
    }
    bound+=BigInt(mult)*(scale*scale/partial+1n)
  }
  // Outside the box, e^{-pi|k|} < 20^{-max k}. Start at max=9.
  // At each level use 6(max+1)^2 terms. Successive bounds have ratio <1/10.
  bound+=600n*scale*10n/(9n*20n**9n)+1n
  if(bound*1000n>=54n*scale) throw Error("trace")
  // R <= S^2 + (3 S)^3/(1-3S) < 0.009.
  if(54n**2n*838n+162n**3n>=9000n*838n)throw Error("R")
  // At c=.5, pi sqrt(2)<4.5. Upper bound e^4.5<100 by Taylor and a tail.
  let z=scale, a=scale
  for(let l=1n;l<=24n;l++){
    a=a*9n/(2n*l)+1n
    z+=a
  }
  if(z+a>=100n*scale)throw Error("lower")
  return {sharp:[2,4,8,16,32,64,128,256,512,1024,2048].map(sharp),
          asymptotic:128/pi**4,Supper:Number(bound)/Number(scale),
          periodicTime:[0.5,0.75,1].map(periodicTime)}
}
console.log(JSON.stringify(cube(),null,2))
