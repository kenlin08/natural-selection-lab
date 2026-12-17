/* 統計函式（不用外部套件）：t 分布、配對 t、Wilcoxon 符號等級（精確）、符號檢定、McNemar（精確）、最小平方斜率 */
function lgamma(x){const c=[76.18009172947146,-86.50532032941677,24.01409824083091,-1.231739572450155,.1208650973866179e-2,-.5395239384953e-5];let y=x,t=x+5.5;t-=(x+.5)*Math.log(t);let s=1.000000000190015;for(const k of c)s+=k/++y;return-t+Math.log(2.5066282746310005*s/x)}
function betacf(a,b,x){const MAXIT=300,EPS=3e-14,FPMIN=1e-300;let qab=a+b,qap=a+1,qam=a-1,c=1,d=1-qab*x/qap;if(Math.abs(d)<FPMIN)d=FPMIN;d=1/d;let h=d;
 for(let m=1;m<=MAXIT;m++){const m2=2*m;let aa=m*(b-m)*x/((qam+m2)*(a+m2));d=1+aa*d;if(Math.abs(d)<FPMIN)d=FPMIN;c=1+aa/c;if(Math.abs(c)<FPMIN)c=FPMIN;d=1/d;h*=d*c;
  aa=-(a+m)*(qab+m)*x/((a+m2)*(qap+m2));d=1+aa*d;if(Math.abs(d)<FPMIN)d=FPMIN;c=1+aa/c;if(Math.abs(c)<FPMIN)c=FPMIN;d=1/d;const del=d*c;h*=del;if(Math.abs(del-1)<EPS)break}return h}
function betai(a,b,x){if(x<=0)return 0;if(x>=1)return 1;const bt=Math.exp(lgamma(a+b)-lgamma(a)-lgamma(b)+a*Math.log(x)+b*Math.log(1-x));return x<(a+1)/(a+b+2)?bt*betacf(a,b,x)/a:1-bt*betacf(b,a,1-x)/b}
const tcdf=(t,df)=>{const p=.5*betai(df/2,.5,df/(df+t*t));return t>=0?1-p:p};
function tinv(p,df){let lo=-100,hi=100;for(let i=0;i<200;i++){const m=(lo+hi)/2;if(tcdf(m,df)<p)lo=m;else hi=m}return(lo+hi)/2}
const mean=a=>a.reduce((x,y)=>x+y,0)/a.length;
const sd=a=>{const m=mean(a);return Math.sqrt(a.reduce((x,y)=>x+(y-m)**2,0)/(a.length-1))};
function binomTwoSided(k,n){if(n===0)return 1;const lg=(m)=>lgamma(m+1);const pmf=i=>Math.exp(lg(n)-lg(i)-lg(n-i)-n*Math.log(2));const lo=Math.min(k,n-k);let s=0;for(let i=0;i<=lo;i++)s+=pmf(i);return Math.min(1,2*s)}
function wilcoxonExact(d){const nz=d.filter(x=>x!==0);const n=nz.length;if(!n)return{W:0,p:1,n:0};
 const idx=nz.map((v,i)=>[Math.abs(v),i]).sort((a,b)=>a[0]-b[0]);const r2=new Array(n);let i=0;while(i<n){let j=i;while(j+1<n&&idx[j+1][0]===idx[i][0])j++;const avg2=(i+1)+(j+1);for(let k=i;k<=j;k++)r2[idx[k][1]]=avg2;i=j+1}
 /* r2 = 兩倍的等級（整數），用動態規劃算所有正負號組合的 W+ 分布 */
 const tot=r2.reduce((a,b)=>a+b,0);let dist=new Float64Array(tot+1);dist[0]=1;for(const r of r2){const nd=new Float64Array(tot+1);for(let s=0;s<=tot;s++)if(dist[s]){nd[s]+=dist[s];nd[s+r]+=dist[s]}dist=nd}
 const total=Math.pow(2,n);let wp=0;nz.forEach((v,k)=>{if(v>0)wp+=r2[k]});let le=0,ge=0;for(let s=0;s<=tot;s++){if(s<=wp)le+=dist[s];if(s>=wp)ge+=dist[s]}
 return{W:wp/2,n,p:Math.min(1,2*Math.min(le,ge)/total)}}
function paired(x,y){/* x、y 依種子對齊；差＝x−y */const d=x.map((v,i)=>v-y[i]);const n=d.length,m=mean(d),s=sd(d),se=s/Math.sqrt(n),t=m/se,df=n-1,tc=tinv(.975,df);
 const pos=d.filter(v=>v>0).length,neg=d.filter(v=>v<0).length;
 return{n,meanX:mean(x),sdX:sd(x),meanY:mean(y),sdY:sd(y),diff:m,sdDiff:s,ci:[m-tc*se,m+tc*se],t,df,p:2*(1-tcdf(Math.abs(t),df)),dz:m/s,wilcoxon:wilcoxonExact(d),sign:{pos,neg,p:binomTwoSided(Math.min(pos,neg),pos+neg)}}}
function oneSample(a){const n=a.length,m=mean(a),s=sd(a),se=s/Math.sqrt(n),t=m/se,df=n-1,tc=tinv(.975,df);return{n,mean:m,sd:s,ci:[m-tc*se,m+tc*se],t,df,p:2*(1-tcdf(Math.abs(t),df))}}
function mcnemar(a,b){/* a、b 為 0/1 陣列（依種子對齊） */let b10=0,b01=0;a.forEach((v,i)=>{if(v&&!b[i])b10++;else if(!v&&b[i])b01++});return{only1:b10,only2:b01,p:binomTwoSided(Math.min(b10,b01),b10+b01)}}
function slope(xs,ys){const mx=mean(xs),my=mean(ys);let sxy=0,sxx=0;xs.forEach((x,i)=>{sxy+=(x-mx)*(ys[i]-my);sxx+=(x-mx)**2});return sxy/sxx}
module.exports={tcdf,tinv,mean,sd,paired,oneSample,mcnemar,wilcoxonExact,binomTwoSided,slope};
if(require.main===module){let ok=true;const chk=(c,m)=>{console.log((c?'通過':'失敗')+'  '+m);if(!c)ok=false};
 chk(Math.abs(tinv(.975,19)-2.0930)<1e-3,`t(0.975, 19) = ${tinv(.975,19).toFixed(4)}（表值 2.0930）`);
 chk(Math.abs(tinv(.975,9)-2.2622)<1e-3,`t(0.975, 9) = ${tinv(.975,9).toFixed(4)}（表值 2.2622）`);
 chk(Math.abs(2*(1-tcdf(2.8609,19))-.01)<2e-4,`t=2.8609, df=19 的雙尾 p = ${(2*(1-tcdf(2.8609,19))).toFixed(4)}（表值 0.0100）`);
 const w=wilcoxonExact([1,2,3,4,5]);chk(Math.abs(w.p-.0625)<1e-12,`Wilcoxon 5 個全正：p = ${w.p}（精確值 2/32 = 0.0625）`);
 const w2=wilcoxonExact([1.5,-2,3,4,-5,6,7,8]);chk(Math.abs(w2.W-29)<1e-12,`Wilcoxon W+ = ${w2.W}（手算 29）、p = ${w2.p.toFixed(4)}`);
 chk(Math.abs(binomTwoSided(0,12)-2*Math.pow(.5,12))<1e-12,`McNemar 12 對 0：p = ${binomTwoSided(0,12).toExponential(3)}`);
 const pr=paired([10,12,14,16],[9,10,11,12]);chk(Math.abs(pr.diff-2.5)<1e-12&&Math.abs(pr.t-3.873)<1e-3&&Math.abs(pr.p-.0305)<1e-3,`配對 t：差 ${pr.diff}、t ${pr.t.toFixed(3)}、p ${pr.p.toFixed(4)}（手算 t=3.873、df=3、p=0.0305）`);
 console.log(ok?'統計函式自我檢查全部通過':'有失敗')}
