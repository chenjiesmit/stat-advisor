/*
 Reproducible validation of the Stat Advisor statistics engine.
 Run:  node validate.js
 Requires Node.js. Uses only the engine file stats_engine.js (no dependencies).

 It checks the engine three ways:
  1) NIST StRD certified datasets (regression Norris, ANOVA SiRstv)
  2) Cross-validation against SciPy reference values (hard-coded targets)
  3) Null-hypothesis p-value calibration (Monte-Carlo): under the null,
     p-values should be ~Uniform(0,1) and the false-positive rate ~5%.
*/
const S = require('./stats_engine.js');

function pass(b){return b ? 'PASS' : 'FAIL';}
function approx(a,b,tol){return isFinite(a) && Math.abs(a-b) <= tol;}

// ---------- 1) NIST StRD certified datasets ----------
const NORRIS=[[0.1,0.2],[338.8,337.4],[118.1,118.2],[888.0,884.6],[9.2,10.1],[228.1,226.5],[668.5,666.3],[998.5,996.3],[449.1,448.6],[778.9,777.0],[559.2,558.2],[0.3,0.4],[0.1,0.6],[778.1,775.5],[668.8,666.9],[339.3,338.0],[448.9,447.5],[10.8,11.6],[557.7,556.0],[228.3,228.1],[998.0,995.8],[888.8,887.6],[119.6,120.2],[0.3,0.3],[0.6,0.3],[557.6,556.8],[339.3,339.1],[888.0,887.2],[998.5,999.0],[778.9,779.0],[10.2,11.1],[117.6,118.3],[228.9,229.2],[668.4,669.1],[449.2,448.9],[0.2,0.5]];
const SIR=[[196.3052,196.1240,196.1890,196.2569,196.3403],[196.3042,196.3825,196.1669,196.3257,196.0422],[196.1303,196.2005,196.2889,196.0343,196.1811],[196.2795,196.1748,196.1494,196.1485,195.9885],[196.2119,196.1051,196.1850,196.0052,196.2090]];
const lr=S.linreg(NORRIS.map(r=>r[1]),NORRIS.map(r=>r[0]));
const an=S.anova(SIR);
console.log('=== 1) NIST StRD certified datasets ===');
console.log('Norris slope     ', lr.slope, '  cert 1.00211681802045   ', pass(approx(lr.slope,1.00211681802045,1e-9)));
console.log('Norris intercept ', lr.intercept, ' cert -0.262323073774029 ', pass(approx(lr.intercept,-0.262323073774029,1e-7)));
console.log('Norris R-squared ', lr.r2, '  cert 0.999993745883712  ', pass(approx(lr.r2,0.999993745883712,1e-12)));
console.log('SiRstv ANOVA F   ', an.F, '  cert 1.18046237440255   ', pass(approx(an.F,1.18046237440255,1e-7)));

// ---------- 2) Cross-validation vs SciPy ----------
const A=[5.1,4.9,5.3,5.0,4.8,5.2,5.4,4.7],B=[6.1,5.9,6.0,6.3,5.8,6.2,5.7,6.4],C=[5.5,5.6,5.4,5.7,5.3,5.8,5.5,5.6];
const P1=[1,2,3,4,5,6,7,8,9,10],P2=[2,1,4,3,6,5,8,7,11,9],X=[1,2,3,4,5,6,7,8,9,10],Y=[2.1,2.0,3.2,3.9,5.1,5.0,6.8,7.1,8.0,9.2];
const cases=[
 ['Welch t-test p',       S.welch(A,B).p,            1.0789760e-6, 1e-9],
 ['Paired t-test p',      S.pairedT(P1,P2).p,        0.7976245,    1e-6],
 ['One-way ANOVA p',      S.anova([A,B,C]).p,        5.406457e-8,  1e-12],
 ['Pearson r',            S.pearson(X,Y).r,          0.9894023,    1e-6],
 ['Spearman rho',         S.spearman(X,Y).r,         0.9757576,    1e-6],
 ['Mann-Whitney U p',     S.mannWhitney(A,B).p,      0.0009391,    5e-5],
 ['Wilcoxon p',           S.wilcoxon(P1,P2).p,       0.824407,     2e-3],
 ['Kruskal-Wallis p',     S.kruskal([A,B,C]).p,      6.539040e-5,  1e-7],
 ['Chi-square Yates p',   S.chi2test([[30,10],[15,25]],true).p, 0.00160365, 1e-6],
 ['Fisher exact p',       S.fisher2x2(8,2,1,5).p,    0.034965,     1e-5],
 ['Shapiro-Wilk W',       S.shapiro([2,4,3,5,7,6,8,5,4,6]).W, 0.98372, 1e-4],
];
console.log('\n=== 2) Cross-validation vs SciPy ===');
cases.forEach(c=>console.log(c[0].padEnd(20), String(c[1]).padEnd(24), 'ref', String(c[2]).padEnd(14), pass(approx(c[1],c[2],c[3]))));

// ---------- 3) Null p-value calibration ----------
function mulberry32(a){return function(){a|=0;a=a+0x6D2B79F5|0;let t=Math.imul(a^a>>>15,1|a);t=t+Math.imul(t^t>>>7,61|t)^t;return((t^t>>>14)>>>0)/4294967296;};}
const rnd=mulberry32(987654321);
function rn(){let u=0,v=0;while(u===0)u=rnd();while(v===0)v=rnd();return Math.sqrt(-2*Math.log(u))*Math.cos(2*Math.PI*v);}
const arr=n=>Array.from({length:n},rn);
function ks(ps){ps=ps.slice().sort((a,b)=>a-b);let d=0;for(let i=0;i<ps.length;i++)d=Math.max(d,Math.abs((i+1)/ps.length-ps[i]),Math.abs(ps[i]-i/ps.length));return d;}
const N=30000;let tP=[],anP=[],peP=[],chP=[];
for(let i=0;i<N;i++){tP.push(S.welch(arr(8),arr(8)).p);anP.push(S.anova([arr(6),arr(6),arr(6)]).p);peP.push(S.pearson(arr(20),arr(20)).p);
 let a=0,b=0,c=0,d=0;for(let k=0;k<100;k++){const r=rnd()<.5,co=rnd()<.5;if(r&&co)a++;else if(r&&!co)b++;else if(!r&&co)c++;else d++;}chP.push(S.chi2test([[a,b],[c,d]],false).p);}
console.log('\n=== 3) Null p-value calibration ('+N+' sims) — expect FPR~5%, KS small ===');
[['Welch t-test',tP],['One-way ANOVA',anP],['Pearson',peP],['Chi-square 2x2',chP]].forEach(([n,p])=>
  console.log(n.padEnd(16),'FPR@0.05='+((p.filter(x=>x<0.05).length/p.length)*100).toFixed(2)+'%','KS='+ks(p).toFixed(4)));
