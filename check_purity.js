// Run with node check_purity.js. Floating point diagnostic, no interval claims.
// Three free Z2 plaquettes as in E20. Atanh(4/5) = log(3).
function experiment() {
  const N=8, ids=Array.from({length:N},(_,i)=>i)
  const sum=xs=>xs.reduce((a,b)=>a+b,0)
  const pop=x=>x ? 1+pop(x&(x-1)) : 0
  const chars=ids.map(x=>ids.map(a=>1-2*(pop(x&a)%2)))
  const kernel=chars.map(row=>sum(row.map((sign,i)=>
    sign*(4/5)**(2*pop(i)+pop(i^(i<<1))))))
  const T=ids.map(x=>ids.map(y=>kernel[x^y]*3**(-pop(x)-pop(y))))
  const sq=M=>M.map(r=>M.map(c=>sum(c.map((x,i)=>x*r[i]))))
  const tr=M=>sum(ids.map(i=>M[i][i]))
  function flags(path,span) {
    if(span.length===N) return [path]
    return ids.filter(x=>!span.includes(x)).flatMap(x=>
      flags([...path,x],[...span,...span.map(y=>x^y)]))
  }
  const orders=flags([],[0])
  if(orders.length!==168) throw Error("bases")
  let out=[]
  for(const s of [2,4,6,8]) {
    let K=T
    for(let j=1;j<s/2;j++)
      K=K.map(r=>T.map(c=>sum(c.map((x,i)=>x*r[i]))))
    const L=sq(K), Z=tr(L), purity=tr(sq(L))/Z**2
    const J=K.map(row=>row.map(x=>x*x/Z))
    const mu=J.map(sum)
    const P=J.map((row,x)=>row.map(y=>y/mu[x]))
    // Separately expose the two end records and compute the posterior martingale.
    const rows=ids.flatMap(x=>ids.flatMap(z=>ids.flatMap(y=>ids.map(v=>
      [x,z,y,v,J[x][y]*J[z][v],J[x][v]*J[z][y]]))))
    function decode(order) {
      const mask=(i,k)=>order.slice(0,k).reduce((a,j)=>2*a+pop(i&j)%2,0)
      let oldVar=0, oldLoss=0, increments=[]
      for(let k=0;k<=3;k++) {
        const laws=new Map()
        for(const [x,z,y,v,p,q] of rows) {
          const key=((x*N+z)*N+mask(y,k))*N+mask(v,k)
          if(!laws.has(key)) laws.set(key,[0,0])
          const a=laws.get(key)
          a[0]+=p; a[1]+=q
        }
        let variance=0, loss=0
        for(const [p,q] of laws.values()){
          variance+=(p-q)**2/(2*(p+q))
          loss+=(Math.sqrt(p)-Math.sqrt(q))**2/2
        }
        if(variance<oldVar-1e-12||loss<oldLoss-1e-12) throw Error("reveal")
        if(k) increments.push([variance-oldVar,loss-oldLoss])
        oldVar=variance; oldLoss=loss
      }
      if(Math.max(Math.abs(oldLoss+purity-1),oldLoss-oldVar,oldVar/2-oldLoss)>1e-11)
        throw Error("posterior")
      return {variance:oldVar,increments}
    }
    const tests=orders.map(order=>{
      const cuts=order.map(a=>ids.map(y=>chars[y][a]))
      let cost=0, overlap=0, exact=0
      for(let x of ids) for(let z of ids) {
        const weight=mu[x]*mu[z]
        const a=sum(ids.map(y=>Math.sqrt(P[x][y]*P[z][y])))
        overlap+=weight*a*a
        function visit(ys,i,p,q) {
          if(i===order.length) return
          const plus=ys.filter(y=>cuts[i][y]>0)
          const minus=ys.filter(y=>cuts[i][y]<0)
          const mass=(k,set)=>sum(set.map(y=>P[k][y]))
          const l=mass(x,plus), r=mass(z,plus)
          const u=mass(x,minus), v=mass(z,minus)
          const h=((Math.sqrt(l/p)-Math.sqrt(r/q))**2+
            (Math.sqrt(u/p)-Math.sqrt(v/q))**2)/2
          cost+=weight*(p+q)*h
          exact+=weight*(1+a)*Math.sqrt(p*q)*h
          visit(plus,i+1,l,r)
          visit(minus,i+1,u,v)
        }
        visit(ids,0,1,1)
      }
      if(Math.max(Math.abs(overlap-purity), Math.abs(exact+purity-1),
                  1-purity-cost)>1e-11) throw Error("identity")
      return {order,cost}
    })
    tests.sort((a,b)=>a.cost-b.cost)
    out.push({s,defect:1-purity,natural:tests.find(x=>x.order.join()==="1,2,4").cost,
        best:tests[0], worst:tests[tests.length-1], naturalDecode:decode([1,2,4]), outerFirst:decode([1,4,2]), parityFirst:decode([7,4,6])})
  }
  return out
}
// Exact rational cross-check of purity and the share seen by the first parity.
// The posterior variance is enclosed by rounding each summand down and up.
function exactCheck(results) {
  const N=8, ids=Array.from({length:N},(_,i)=>i)
  const sum=xs=>xs.reduce((a,b)=>a+b,0n)
  const pop=x=>x ? 1+pop(x&(x-1)) : 0
  const d=ids.map(i=>2*pop(i)+pop(i^(i<<1)))
  const D=Math.max(...d)
  const k=ids.map(x=>sum(ids.map(i=>(pop(x&i)%2?-1n:1n)*
            4n**BigInt(d[i])*5n**BigInt(D-d[i]))))
  const T=ids.map(x=>ids.map(y=>k[x^y]*3n**BigInt(6-pop(x)-pop(y))))
  const mul=(A,B)=>A.map(r=>B.map(c=>sum(c.map((x,i)=>x*r[i]))))
  const tr=M=>sum(ids.map(i=>M[i][i]))
  const unit=10n**16n
  for(const result of results) {
    let K=T
    for(let j=1;j<result.s/2;j++) K=mul(K,T)
    const L=mul(K,K), Z2=tr(L)**2n, defect=Z2-tr(mul(L,L))
    const enclosed=(masks)=>{
      const mass=new Map()
      const code=i=>masks.reduce((a,j)=>2*a+pop(i&j)%2,0)
      for(const x of ids) for(const z of ids) for(const y of ids) for(const v of ids){
        const key=((x*N+z)*N+code(y))*N+code(v)
        if(!mass.has(key)) mass.set(key,[0n,0n])
        const a=mass.get(key)
        a[0]+=(K[x][y]*K[z][v])**2n
        a[1]+=(K[x][v]*K[z][y])**2n
      }
      const low=sum([...mass.values()].map(([p,q])=>unit*(p-q)**2n/(2n*Z2*(p+q))))
      return [low,low+BigInt(mass.size)]
    }
    const [lo,hi]=enclosed([1,2,4]), [a,b]=enclosed([7])
    if(2n*a<=hi || (result.s===4 && (100n*a<=60n*hi || 100n*b>=62n*lo))) throw Error("share")
    if(result.s===2 ? (1000n*defect<=19n*Z2) : (1000n*hi>=19n*unit))
      throw Error("threshold")
    if(Math.abs(Number(defect*unit/Z2)/1e16-result.defect)>1e-12) throw Error("trace")
    result.exactVarianceEnclosure=[lo,hi].map(x=>Number(x)/1e16)
    result.parityShareEnclosure=[Number(a)/Number(hi),Number(b)/Number(lo)]
  }
}
const results=experiment()
exactCheck(results)
console.log(JSON.stringify(results,null,2))
