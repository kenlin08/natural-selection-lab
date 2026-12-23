/* 獨立核對：用另一套統計程式（../v2.2-validation/stats.js，JavaScript 自寫的 t 分布、精確 Wilcoxon、二項檢定）
   只讀各實驗的 raw_data.csv，從頭重算 comparison.csv 的每一項比較，再和 analyze.py（Python＋scipy）的結果逐項比對。
   衍生指標（左右差距、D、保留比例…）也從原始欄位重算，不用 raw_data.csv 裡算好的欄位。用法：node verify_stats.js */
const fs=require('fs'),path=require('path'),S=require('../v2.2-validation/stats.js');
const csv=f=>{const L=fs.readFileSync(f,'utf8').replace(/^\ufeff/,'').trim().split(/\r?\n/).map(l=>{const o=[];let c='',q=false;for(const h of l){if(h==='"')q=!q;else if(h===','&&!q){o.push(c);c=''}else c+=h}o.push(c);return o});return L.slice(1).map(r=>Object.fromEntries(L[0].map((k,i)=>[k,r[i]])))};
const N=x=>x===''||x===undefined?NaN:+x,seeds=Array.from({length:30},(_,i)=>501+i);
let total=0,maxRel={diff:0,lo:0,hi:0,dz:0,pt:0,ps:0},wil=[],bad=0;
for(const d of fs.readdirSync(__dirname).filter(x=>/^exp\d_/.test(x)).sort()){
 const raw=csv(path.join(__dirname,d,'raw_data.csv')),comp=csv(path.join(__dirname,d,'comparison.csv')),ix=new Map(raw.map(r=>[r['組別']+'|'+r['種子']+'|'+r['代'],r]));
 const get=(g,s,t)=>ix.get(g+'|'+s+'|'+t);
 const M={'左右平均體色差距':r=>Math.abs(N(r['左區平均體色'])-N(r['右區平均體色'])),'平均體色與背景的差距D':r=>Math.abs(N(r['平均體色'])-N(r['左區背景'])),'兩端比例（淺＋深）':r=>N(r['淺色比例（<33.3）'])+N(r['深色比例（>66.7）']),
  '體色=0或100的比例':r=>N(r['體色=0比例'])+N(r['體色=100比例']),'|平均體色 − 50|':r=>Math.abs(N(r['平均體色'])-50),'兩區與各自背景的平均差距':r=>(Math.abs(N(r['左區平均體色'])-15)+Math.abs(N(r['右區平均體色'])-85))/2,
  '本代跨區交配比例':r=>N(r['本代跨區交配數'])/N(r['本代交配配對數']),'跨區基因流比例m':r=>(N(r['本代子代中母親出生在另一側的隻數'])+N(r['本代子代中父親出生在另一側的隻數']))};
 const val=(m,g,s,t)=>{const r=get(g,s,t);return M[m]?M[m](r):N(r[m])};
 const avg=(f,a,b)=>{let q=0,n=0;for(let t=a;t<=b;t++){const v=f(t);if(Number.isFinite(v)){q+=v;n++}}return n?q/n:NaN};
 for(const c of comp){const L=c['比較'],m=c['指標'],t=c['代'];let A,B;const mm=L.match(/^(.+)：第(\d+)代 − 第(\d+)代$/),di=L.match(/^（(.+)第120−100代）−（(.+)第120−100代）$/),one=L.match(/^(.+)：第100–119代平均 − 0$/),two=L.match(/^(.+) − (.+)$/);
  const base=m.replace('（保留正負號）','');
  if(di){A=seeds.map(s=>val(m,di[1],s,120)-val(m,di[1],s,100));B=seeds.map(s=>val(m,di[2],s,120)-val(m,di[2],s,100))}
  else if(one){A=seeds.map(s=>avg(t=>val(m,one[1],s,t),100,119));B=A.map(()=>0)}
  else if(mm){A=seeds.map(s=>val(base,mm[1],s,mm[2]));B=seeds.map(s=>val(base,mm[1],s,mm[3]))}
  else{const[,a,b]=two;let f;
   if(m==='|第100代平均體色 − 第0代平均體色|')f=(g,s)=>Math.abs(val('平均體色',g,s,100)-val('平均體色',g,s,0));
   else if(m.startsWith('等位基因效應值標準差保留'))f=(g,s)=>val('體色等位基因效應值標準差',g,s,100)/val('體色等位基因效應值標準差',g,s,0);
   else if(m.startsWith('體色表現型標準差保留'))f=(g,s)=>val('體色表現型標準差',g,s,100)/val('體色表現型標準差',g,s,0);
   else if(m.startsWith('跨區交配比例'))f=(g,s)=>avg(t=>val('本代跨區交配比例',g,s,t),0,99);
   else if(m.startsWith('跨區基因流比例m'))f=(g,s)=>avg(t=>val('跨區基因流比例m',g,s,t)/(2*N(get(g,s,t+1)['族群數量'])),0,99);
   else f=(g,s)=>val(m,g,s,t);
   A=seeds.map(s=>f(a,s));B=seeds.map(s=>f(b,s))}
  const k=A.map((v,i)=>Number.isFinite(v)&&Number.isFinite(B[i])),x=A.filter((v,i)=>k[i]),y=B.filter((v,i)=>k[i]),r=S.oneSample(x.map((v,i)=>v-y[i])),df=x.map((v,i)=>v-y[i]);
  const pos=df.filter(v=>v>0).length,nz=df.filter(v=>v!==0).length,ps=S.binomTwoSided(pos,nz),w=S.wilcoxonExact(df),abs=df.map(Math.abs),ties=new Set(abs).size<abs.length||nz<df.length;
  const scale=r.sd,cmp=(key,v,e,den)=>{const q=Math.abs(v-N(e))/den;maxRel[key]=Math.max(maxRel[key],q);if(q>(key==='pt'||key==='ps'?1e-3:2e-3)){bad++;console.log('不一致',d,L,m,key,v,e)}};
  cmp('diff',r.mean,c['差值平均'],scale);cmp('lo',r.ci[0],c['差值95%信賴區間下限'],scale);cmp('hi',r.ci[1],c['差值95%信賴區間上限'],scale);cmp('dz',r.mean/r.sd,c['效果量dz'],1);cmp('pt',r.p,c['p（配對t）'],1);cmp('ps',ps,c['p（符號檢定）'],1);
  if(+c['配對種子數']!==x.length){bad++;console.log('種子數不一致',d,L,m)}
  wil.push([Math.abs(w.p-N(c['p（Wilcoxon）'])),ties,d,L,m,w.p,c['p（Wilcoxon）']]);total++}}
const nt=wil.filter(q=>!q[1]),ti=wil.filter(q=>q[1]);
console.log(`重算 ${total} 項比較，不一致 ${bad} 項。`);
console.log('最大誤差（差值與信賴區間以差值標準差為單位）：',Object.entries(maxRel).map(([k,v])=>k+' '+v.toExponential(1)).join('、'));
console.log(`Wilcoxon：沒有同分的 ${nt.length} 項，p 最大差 ${Math.max(...nt.map(q=>q[0])).toExponential(1)}；有同分或差為 0 的 ${ti.length} 項（兩套程式處理同分的方法不同），p 最大差 ${ti.length?Math.max(...ti.map(q=>q[0])).toFixed(4):0}`);
for(const q of ti.filter(q=>q[0]>.01))console.log('   同分差異較大：',q[2],q[3],q[4],'JS',q[5].toFixed(4),'Python',q[6]);
const flip=wil.filter(q=>(q[5]<.05)!==(N(q[6])<.05));console.log('兩套程式在 0.05 判斷上不同的 Wilcoxon：'+(flip.length?flip.map(q=>q.slice(2).join(' ')).join('；'):'無'));process.exit(bad||flip.length?1:0);
