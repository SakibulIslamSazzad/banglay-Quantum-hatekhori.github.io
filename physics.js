(function(root){
const P={
 bloch(theta,phi,r=1){return [r*Math.sin(theta)*Math.cos(phi),r*Math.sin(theta)*Math.sin(phi),r*Math.cos(theta)];},
 rabi(t,omega,delta){const q=Math.hypot(omega,delta/2);return q===0?0:(omega/q)**2*Math.sin(q*t)**2;},
 well(x,n,L){return x<0||x>L?0:Math.sqrt(2/L)*Math.sin(n*Math.PI*x/L);},
 tunnel(E,V,L){if(E<=0)return 0;if(V===0||L===0)return 1;if(Math.abs(E-V)<1e-9)return 1/(1+V*L*L/4);const d=Math.abs(V-E),s=E<V?Math.sinh(Math.sqrt(d)*L):Math.sin(Math.sqrt(d)*L);return 1/(1+V*V*s*s/(4*E*d));},
 hermite(n,x){if(n===0)return 1;if(n===1)return 2*x;let a=1,b=2*x;for(let k=2;k<=n;k++){const c=2*x*b-2*(k-1)*a;a=b;b=c;}return b;},
 factorial(n){let f=1;for(let k=2;k<=n;k++)f*=k;return f;},
 oscillator(x,n){return P.hermite(n,x)*Math.exp(-x*x/2)/Math.sqrt(2**n*P.factorial(n)*Math.sqrt(Math.PI));},
 bandTrace(E,V,L1,L2){function layer(d,L){if(Math.abs(d)<1e-9)return [1,-L,0,1];let k=Math.sqrt(Math.abs(d)),c=d>0?Math.cos(k*L):Math.cosh(k*L),s=d>0?Math.sin(k*L):Math.sinh(k*L);return [c,-s/k,(d>0?1:-1)*k*s,c];}const a=layer(E,L1),b=layer(E-V,L2);return (a[0]*b[0]+a[1]*b[2]+a[2]*b[1]+a[3]*b[3])/2;},
 tomography(theta,phi,r){const s=P.bloch(theta,phi,r);return {s,purity:(1+r*r)/2,rho00:(1+s[2])/2,rho11:(1-s[2])/2,re:s[0]/2,im:-s[1]/2,prob:s.map(v=>(1+v)/2)};},
 entanglement(chi){const a=Math.cos(chi),b=Math.sin(chi);return {p00:a*a,p11:b*b,purity:a**4+b**4,concurrence:Math.abs(2*a*b)};}
};root.QuantumPhysics=P;if(typeof module!=='undefined')module.exports=P;
})(typeof window!=='undefined'?window:globalThis);