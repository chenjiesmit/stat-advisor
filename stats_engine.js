const S={};
S.mean=a=>a.reduce((s,x)=>s+x,0)/a.length;
S.variance=a=>{const m=S.mean(a);return a.reduce((s,x)=>s+(x-m)**2,0)/(a.length-1);};
S.sd=a=>Math.sqrt(S.variance(a));
S.lgamma=function(z){const g=[676.5203681218851,-1259.1392167224028,771.32342877765313,-176.61502916214059,12.507343278686905,-0.13857109526572012,9.9843695780195716e-6,1.5056327351493116e-7];if(z<0.5)return Math.log(Math.PI/Math.sin(Math.PI*z))-S.lgamma(1-z);z-=1;let x=0.99999999999980993;for(let i=0;i<g.length;i++)x+=g[i]/(z+i+1);const t=z+g.length-0.5;return 0.5*Math.log(2*Math.PI)+(z+0.5)*Math.log(t)-t+Math.log(x);};
S.betacf=function(a,b,x){let c=1,d=1-(a+b)*x/(a+1);if(Math.abs(d)<1e-30)d=1e-30;d=1/d;let h=d;for(let m=1;m<=300;m++){const m2=2*m;let aa=m*(b-m)*x/((a+m2-1)*(a+m2));d=1+aa*d;if(Math.abs(d)<1e-30)d=1e-30;c=1+aa/c;if(Math.abs(c)<1e-30)c=1e-30;d=1/d;h*=d*c;aa=-(a+m)*(a+b+m)*x/((a+m2)*(a+m2+1));d=1+aa*d;if(Math.abs(d)<1e-30)d=1e-30;c=1+aa/c;if(Math.abs(c)<1e-30)c=1e-30;d=1/d;const del=d*c;h*=del;if(Math.abs(del-1)<1e-12)break;}return h;};
S.betai=function(a,b,x){if(x<=0)return 0;if(x>=1)return 1;const lb=Math.exp(S.lgamma(a+b)-S.lgamma(a)-S.lgamma(b)+a*Math.log(x)+b*Math.log(1-x));return x<(a+1)/(a+b+2)?lb*S.betacf(a,b,x)/a:1-lb*S.betacf(b,a,1-x)/b;};
// regularized lower incomplete gamma P(s,x)
S.gammaP=function(s,x){if(x<=0)return 0;if(x<s+1){let ap=s,sum=1/s,del=sum;for(let n=0;n<300;n++){ap++;del*=x/ap;sum+=del;if(Math.abs(del)<Math.abs(sum)*1e-14)break;}return sum*Math.exp(-x+s*Math.log(x)-S.lgamma(s));}else{let b=x+1-s,c=1e30,d=1/b,h=d;for(let i=1;i<=300;i++){const an=-i*(i-s);b+=2;d=an*d+b;if(Math.abs(d)<1e-30)d=1e-30;c=b+an/c;if(Math.abs(c)<1e-30)c=1e-30;d=1/d;const del=d*c;h*=del;if(Math.abs(del-1)<1e-14)break;}return 1-Math.exp(-x+s*Math.log(x)-S.lgamma(s))*h;}};
S.chi2P=(x,k)=>x<=0?1:1-S.gammaP(k/2,x/2);            // upper tail
S.tP=(t,df)=>S.betai(df/2,0.5,df/(df+t*t));            // two-sided
S.fP=(f,d1,d2)=>f<=0?1:S.betai(d2/2,d1/2,d2/(d2+d1*f)); // upper tail
S.erf=function(x){const t=1/(1+0.3275911*Math.abs(x));const y=1-(((((1.061405429*t-1.453152027)*t)+1.421413741)*t-0.284496736)*t+0.254829592)*t*Math.exp(-x*x);return x>=0?y:-y;};
S.normP=z=>2*(1-0.5*(1+S.erf(Math.abs(z)/Math.SQRT2))); // two-sided

S.welch=function(a,b){const ma=S.mean(a),mb=S.mean(b),va=S.variance(a)/a.length,vb=S.variance(b)/b.length;const t=(ma-mb)/Math.sqrt(va+vb);const df=(va+vb)**2/((va*va)/(a.length-1)+(vb*vb)/(b.length-1));return {t,df,p:S.tP(t,df)};};
S.studentT=function(a,b){const na=a.length,nb=b.length,ma=S.mean(a),mb=S.mean(b);const sp=((na-1)*S.variance(a)+(nb-1)*S.variance(b))/(na+nb-2);const t=(ma-mb)/Math.sqrt(sp*(1/na+1/nb));const df=na+nb-2;return {t,df,p:S.tP(t,df)};};
S.pairedT=function(a,b){const d=a.map((x,i)=>x-b[i]);const m=S.mean(d),s=S.sd(d),n=d.length;const t=m/(s/Math.sqrt(n));const df=n-1;return {t,df,p:S.tP(t,df)};};
S.anova=function(groups){const k=groups.length;const all=[].concat(...groups);const N=all.length;const gm=S.mean(all);let ssb=0,ssw=0;groups.forEach(g=>{const m=S.mean(g);ssb+=g.length*(m-gm)**2;g.forEach(x=>ssw+=(x-m)**2);});const df1=k-1,df2=N-k;const F=(ssb/df1)/(ssw/df2);return {F,df1,df2,p:S.fP(F,df1,df2)};};
S.pearson=function(x,y){const n=x.length,mx=S.mean(x),my=S.mean(y);let sxy=0,sxx=0,syy=0;for(let i=0;i<n;i++){sxy+=(x[i]-mx)*(y[i]-my);sxx+=(x[i]-mx)**2;syy+=(y[i]-my)**2;}const r=sxy/Math.sqrt(sxx*syy);const t=r*Math.sqrt((n-2)/(1-r*r));return {r,t,df:n-2,p:S.tP(t,n-2)};};
S.rank=function(a){const idx=a.map((v,i)=>[v,i]).sort((p,q)=>p[0]-q[0]);const r=new Array(a.length);let i=0;while(i<idx.length){let j=i;while(j+1<idx.length&&idx[j+1][0]===idx[i][0])j++;const avg=(i+j)/2+1;for(let k=i;k<=j;k++)r[idx[k][1]]=avg;i=j+1;}return r;};
S.spearman=function(x,y){const rx=S.rank(x),ry=S.rank(y);return S.pearson(rx,ry);};
S.linreg=function(x,y){const n=x.length,mx=S.mean(x),my=S.mean(y);let sxy=0,sxx=0;for(let i=0;i<n;i++){sxy+=(x[i]-mx)*(y[i]-my);sxx+=(x[i]-mx)**2;}const b=sxy/sxx,a=my-b*mx;let sse=0,sst=0;for(let i=0;i<n;i++){const yh=a+b*x[i];sse+=(y[i]-yh)**2;sst+=(y[i]-my)**2;}const r2=1-sse/sst;const seb=Math.sqrt((sse/(n-2))/sxx);const t=b/seb;return {slope:b,intercept:a,r2,t,df:n-2,p:S.tP(t,n-2)};};
S.mannWhitney=function(a,b){const n1=a.length,n2=b.length;const all=a.map(v=>[v,0]).concat(b.map(v=>[v,1]));const vals=all.map(d=>d[0]);const ranks=S.rank(vals);let R1=0;for(let i=0;i<all.length;i++)if(all[i][1]===0)R1+=ranks[i];const U1=R1-n1*(n1+1)/2;const U2=n1*n2-U1;const U=Math.min(U1,U2);const mu=n1*n2/2;
 // tie correction
 const counts={};vals.forEach(v=>counts[v]=(counts[v]||0)+1);let tie=0;Object.values(counts).forEach(t=>tie+=t**3-t);const N=n1+n2;const sigma=Math.sqrt(n1*n2/12*((N+1)-tie/(N*(N-1))));const z=(U-mu+0.5*Math.sign(mu-U))/sigma; // continuity
 return {U:U1,z,p:S.normP(z)};};
S.wilcoxon=function(a,b){const d=a.map((x,i)=>x-b[i]).filter(x=>x!==0);const ad=d.map(Math.abs);const r=S.rank(ad);let Wp=0,Wm=0;d.forEach((v,i)=>{if(v>0)Wp+=r[i];else Wm+=r[i];});const n=d.length;const T=Math.min(Wp,Wm);const mu=n*(n+1)/4;const cnt={};ad.forEach(v=>cnt[v]=(cnt[v]||0)+1);let tie=0;Object.values(cnt).forEach(t=>tie+=t**3-t);const sig=Math.sqrt(n*(n+1)*(2*n+1)/24-tie/48);const z=(T-mu+0.5)/sig;return {W:T,z,p:S.normP(z)};};
S.kruskal=function(groups){const all=[].concat(...groups);const N=all.length;const ranks=S.rank(all);let idx=0;let H=0;groups.forEach(g=>{let Rg=0;for(let i=0;i<g.length;i++)Rg+=ranks[idx++];H+=Rg*Rg/g.length;});H=12/(N*(N+1))*H-3*(N+1);
 const counts={};all.forEach(v=>counts[v]=(counts[v]||0)+1);let tie=0;Object.values(counts).forEach(t=>tie+=t**3-t);H=H/(1-tie/(N**3-N));const df=groups.length-1;return {H,df,p:S.chi2P(H,df)};};
S.chi2test=function(table,yates){const rows=table.length,cols=table[0].length;const rt=table.map(r=>r.reduce((s,x)=>s+x,0));const ct=table[0].map((_,j)=>table.reduce((s,r)=>s+r[j],0));const N=rt.reduce((s,x)=>s+x,0);let chi=0;for(let i=0;i<rows;i++)for(let j=0;j<cols;j++){const e=rt[i]*ct[j]/N;let d=Math.abs(table[i][j]-e);if(yates)d=Math.max(0,d-0.5);chi+=d*d/e;}const df=(rows-1)*(cols-1);return {chi2:chi,df,p:S.chi2P(chi,df)};};
S.fisher2x2=function(a,b,c,d){const lf=n=>S.lgamma(n+1);const r1=a+b,r2=c+d,c1=a+c,c2=b+d,N=a+b+c+d;const logp=k=>lf(r1)+lf(r2)+lf(c1)+lf(c2)-lf(N)-lf(k)-lf(r1-k)-lf(c1-k)-lf(c2-(r1-k));const obs=logp(a);let p=0;const lo=Math.max(0,r1-c2),hi=Math.min(r1,c1);for(let k=lo;k<=hi;k++){const lp=logp(k);if(lp<=obs+1e-9)p+=Math.exp(lp);}return {p:Math.min(1,p)};};
S.normaltest=function(a){const n=a.length,m=S.mean(a);let m2=0,m3=0,m4=0;a.forEach(x=>{const dd=x-m;m2+=dd*dd;m3+=dd**3;m4+=dd**4;});m2/=n;m3/=n;m4/=n;const g1=m3/Math.pow(m2,1.5),g2=m4/(m2*m2)-3;
 // skewness test
 const Y=g1*Math.sqrt((n+1)*(n+3)/(6*(n-2)));const b2=3*(n*n+27*n-70)*(n+1)*(n+3)/((n-2)*(n+5)*(n+7)*(n+9));const W2=-1+Math.sqrt(2*(b2-1));const delta=1/Math.sqrt(Math.log(Math.sqrt(W2)));const alpha=Math.sqrt(2/(W2-1));const Z1=delta*Math.log(Y/alpha+Math.sqrt((Y/alpha)**2+1));
 // kurtosis test
 const Eb2=3*(n-1)/(n+1);const varb2=24*n*(n-2)*(n-3)/((n+1)**2*(n+3)*(n+5));const xk=(g2+3-Eb2)/Math.sqrt(varb2);const sb1=6*(n*n-5*n+2)/((n+7)*(n+9))*Math.sqrt(6*(n+3)*(n+5)/(n*(n-2)*(n-3)));const A=6+8/sb1*(2/sb1+Math.sqrt(1+4/(sb1*sb1)));const Z2=((1-2/(9*A))-Math.cbrt((1-2/A)/(1+xk*Math.sqrt(2/(A-4)))))/Math.sqrt(2/(9*A));
 const K2=Z1*Z1+Z2*Z2;return {K2,p:S.chi2P(K2,2),skew:g1,kurt:g2};};
module.exports=S;

S.oneSampleT=function(a,mu){const m=S.mean(a),s=S.sd(a),n=a.length;const t=(m-mu)/(s/Math.sqrt(n));return {t,df:n-1,p:S.tP(t,n-1),mean:m};};
S.tInv=function(p,df){let lo=0,hi=1000;for(let i=0;i<200;i++){const mid=(lo+hi)/2;if(S.tP(mid,df)>p)lo=mid;else hi=mid;}return (lo+hi)/2;};
S.ciMean=function(a,conf){conf=conf||0.95;const m=S.mean(a),se=S.sd(a)/Math.sqrt(a.length);const tc=S.tInv(1-conf,a.length-1);return [m-tc*se,m+tc*se];};
S.ciDiff=function(a,b,conf){conf=conf||0.95;const ma=S.mean(a),mb=S.mean(b),va=S.variance(a)/a.length,vb=S.variance(b)/b.length;const df=(va+vb)**2/((va*va)/(a.length-1)+(vb*vb)/(b.length-1));const tc=S.tInv(1-conf,df);const se=Math.sqrt(va+vb);return [(ma-mb)-tc*se,(ma-mb)+tc*se];};
S.levene=function(groups){ // Brown-Forsythe (center=median)
  const med=a=>{const s=[...a].sort((p,q)=>p-q);const n=s.length;return n%2?s[(n-1)/2]:(s[n/2-1]+s[n/2])/2;};
  const z=groups.map(g=>{const m=med(g);return g.map(x=>Math.abs(x-m));});
  return S.anova(z); // F on |deviations|
};
S.chi2gof=function(obs,exp){const k=obs.length;if(!exp){const tot=obs.reduce((s,x)=>s+x,0);exp=obs.map(()=>tot/k);}let chi=0;for(let i=0;i<k;i++)chi+=(obs[i]-exp[i])**2/exp[i];const df=k-1;return {chi2:chi,df,p:S.chi2P(chi,df)};};
S.friedman=function(rows){ // rows: subjects x k treatments
  const n=rows.length,k=rows[0].length;const Rsum=new Array(k).fill(0);let tieTerm=0;
  rows.forEach(r=>{const rk=S.rank(r);for(let j=0;j<k;j++)Rsum[j]+=rk[j];const cnt={};r.forEach(v=>cnt[v]=(cnt[v]||0)+1);Object.values(cnt).forEach(t=>tieTerm+=t**3-t);});
  let chi=12/(n*k*(k+1))*Rsum.reduce((s,R)=>s+R*R,0)-3*n*(k+1);
  const corr=1-tieTerm/(n*(k**3-k));if(corr>0)chi=chi/corr;const df=k-1;return {chi2:chi,df,p:S.chi2P(chi,df)};
};
S.rmAnova=function(rows){ // subjects x k
  const n=rows.length,k=rows[0].length;const all=[].concat(...rows);const gm=S.mean(all);
  const colMean=j=>S.mean(rows.map(r=>r[j]));const rowMean=i=>S.mean(rows[i]);
  let sst=0;all.forEach(x=>sst+=(x-gm)**2);
  let sstr=0;for(let j=0;j<k;j++)sstr+=n*(colMean(j)-gm)**2;
  let sssub=0;for(let i=0;i<n;i++)sssub+=k*(rowMean(i)-gm)**2;
  const sse=sst-sstr-sssub;const dft=k-1,dfe=(k-1)*(n-1);const F=(sstr/dft)/(sse/dfe);
  return {F,df1:dft,df2:dfe,p:S.fP(F,dft,dfe)};
};
S.kendall=function(x,y){const n=x.length;let C=0,D=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){const s=Math.sign(x[i]-x[j])*Math.sign(y[i]-y[j]);if(s>0)C++;else if(s<0)D--;}D=-D;
  // tie counts
  const tc=arr=>{const m={};arr.forEach(v=>m[v]=(m[v]||0)+1);let t=0;Object.values(m).forEach(c=>t+=c*(c-1)/2);return t;};
  const n0=n*(n-1)/2,tx=tc(x),ty=tc(y);const tau=(C-D)/Math.sqrt((n0-tx)*(n0-ty));
  const z=3*(C-D)/Math.sqrt(n*(n-1)*(2*n+5)/2);return {tau,z,p:S.normP(z)};
};
module.exports=S;

// ---- power / sample size ----
S.normInv=function(p){ // Acklam's inverse normal CDF
  if(p<=0)return -Infinity;if(p>=1)return Infinity;
  const a=[-3.969683028665376e1,2.209460984245205e2,-2.759285104469687e2,1.383577518672690e2,-3.066479806614716e1,2.506628277459239];
  const b=[-5.447609879822406e1,1.615858368580409e2,-1.556989798598866e2,6.680131188771972e1,-1.328068155288572e1];
  const c=[-7.784894002430293e-3,-3.223964580411365e-1,-2.400758277161838,-2.549732539343734,4.374664141464968,2.938163982698783];
  const d=[7.784695709041462e-3,3.224671290700398e-1,2.445134137142996,3.754408661907416];
  const pl=0.02425;let q,r;
  if(p<pl){q=Math.sqrt(-2*Math.log(p));return (((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5])/((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1);}
  if(p<=1-pl){q=p-0.5;r=q*q;return (((((a[0]*r+a[1])*r+a[2])*r+a[3])*r+a[4])*r+a[5])*q/(((((b[0]*r+b[1])*r+b[2])*r+b[3])*r+b[4])*r+1);}
  q=Math.sqrt(-2*Math.log(1-p));return -(((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5])/((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1);
};
S.Phi=z=>0.5*(1+S.erf(z/Math.SQRT2));
S.powerT2=function(n,d,alpha){alpha=alpha||0.05;const za=S.normInv(1-alpha/2);const ncp=Math.abs(d)*Math.sqrt(n/2);return S.Phi(ncp-za);}; // per-group n
S.nForT2=function(d,power,alpha){power=power||0.8;alpha=alpha||0.05;const za=S.normInv(1-alpha/2),zb=S.normInv(power);return Math.ceil(2*(za+zb)**2/(d*d))+1;};
S.nForPaired=function(dz,power,alpha){power=power||0.8;alpha=alpha||0.05;const za=S.normInv(1-alpha/2),zb=S.normInv(power);return Math.ceil((za+zb)**2/(dz*dz))+1;};
S.nForCorr=function(r,power,alpha){power=power||0.8;alpha=alpha||0.05;const za=S.normInv(1-alpha/2),zb=S.normInv(power);const C=0.5*Math.log((1+Math.abs(r))/(1-Math.abs(r)));return Math.ceil((za+zb)**2/(C*C))+3;};
module.exports=S;

S.holm=function(ps){const m=ps.length;const idx=ps.map((p,i)=>[p,i]).sort((a,b)=>a[0]-b[0]);const adj=new Array(m);let prev=0;idx.forEach((pi,r)=>{let a=(m-r)*pi[0];a=Math.min(1,Math.max(a,prev));prev=a;adj[pi[1]]=a;});return adj;};
S.dunn=function(groups){const all=[].concat(...groups);const N=all.length;const ranks=S.rank(all);let idx=0;const Rm=[],ns=[];groups.forEach(g=>{let s=0;for(let k=0;k<g.length;k++)s+=ranks[idx++];Rm.push(s/g.length);ns.push(g.length);});const cnt={};all.forEach(v=>cnt[v]=(cnt[v]||0)+1);let tie=0;Object.values(cnt).forEach(t=>tie+=t**3-t);const sig2=(N*(N+1)/12)*(1-tie/(N*(N*N-1)));const pairs=[];for(let i=0;i<groups.length;i++)for(let j=i+1;j<groups.length;j++){const se=Math.sqrt(sig2*(1/ns[i]+1/ns[j]));const z=Math.abs(Rm[i]-Rm[j])/se;pairs.push({i,j,z,p:S.normP(z)});}return pairs;};
module.exports=S;

S.shapiro=function(xs){var x=xs.slice().sort(function(p,q){return p-q;});var n=x.length;if(n<3)return{W:NaN,p:NaN};
 var m=[];for(var i=1;i<=n;i++)m.push(S.normInv((i-0.375)/(n+0.25)));
 var msum=m.reduce(function(s,v){return s+v*v;},0);var a=new Array(n).fill(0);var u=1/Math.sqrt(n);
 var an=m[n-1]/Math.sqrt(msum)+(-2.706056*Math.pow(u,5)+4.434685*Math.pow(u,4)-2.071190*Math.pow(u,3)-0.147981*u*u+0.221157*u);
 var phi;
 if(n>5){var an1=m[n-2]/Math.sqrt(msum)+(-3.582633*Math.pow(u,5)+5.682633*Math.pow(u,4)-1.752461*Math.pow(u,3)-0.293762*u*u+0.042981*u);
  phi=(msum-2*m[n-1]*m[n-1]-2*m[n-2]*m[n-2])/(1-2*an*an-2*an1*an1);
  a[n-1]=an;a[0]=-an;a[n-2]=an1;a[1]=-an1;for(var i=2;i<n-2;i++)a[i]=m[i]/Math.sqrt(phi);
 }else{phi=(msum-2*m[n-1]*m[n-1])/(1-2*an*an);a[n-1]=an;a[0]=-an;for(var i=1;i<n-1;i++)a[i]=m[i]/Math.sqrt(phi);}
 var xbar=x.reduce(function(s,v){return s+v;},0)/n;var num=0;for(var i=0;i<n;i++)num+=a[i]*x[i];num=num*num;
 var den=0;for(var i=0;i<n;i++)den+=(x[i]-xbar)*(x[i]-xbar);var W=num/den;var p;
 if(n===3){p=6/Math.PI*(Math.asin(Math.sqrt(W))-Math.asin(Math.sqrt(0.75)));}
 else{var ln=Math.log,mu,sig,z,w;if(n<=11){var g=-2.273+0.459*n;w=-ln(g-ln(1-W));mu=0.5440-0.39978*n+0.025054*n*n-0.0006714*n*n*n;sig=Math.exp(1.3822-0.77857*n+0.062767*n*n-0.0020322*n*n*n);z=(w-mu)/sig;}else{w=ln(1-W);var L=ln(n);mu=-1.5861-0.31082*L-0.083751*L*L+0.0038915*L*L*L;sig=Math.exp(-0.4803-0.082676*L+0.0030302*L*L);z=(w-mu)/sig;}p=1-S.Phi(z);}
 return {W:W,p:Math.max(0,Math.min(1,p))};};
module.exports=S;
