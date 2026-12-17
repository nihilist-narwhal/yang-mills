// Exact rational tail budgets in E24. Run with node check_detector_tail.js.
function tests(){
 const rows=[]
 for(const [r,k,tau,root] of [[48,48,22,14],[21,20,67,24]]){
   // tau in units of 10^-12, root in units of 10^-6
   const p=BigInt(r),m=BigInt(k+2)
   const A=p**BigInt(k+1),B=100n**BigInt(k+1)
   const v=100n*m*m,u=p*(m+1n)**2n
   if(u>=v||18n*m*m*A*v*10n**12n>=BigInt(tau)*(v-u)*(B-A))throw Error("tail")
   if(8*tau>=root*root)throw Error("defect")
   rows.push({r:r/100,k,tau:tau/1e12,root:root/1e6})
 }
 return rows
}
console.log(JSON.stringify(tests()))
