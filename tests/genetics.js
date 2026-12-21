/* 遺傳機制檢查（V2.2.2 新增）。不改 src/sim.js：只在 Node.js 載入時，把 gamete（組合子代基因）、mutate（突變）、mk（出生）
   各包一層「只記錄、不呼叫隨機數、不改任何狀態」的函式，跑多種設定，逐一檢查：
   1. 有性生殖：子代每個基因座的兩份等位基因，一份是母親兩份之一、一份是父親兩份之一；母親是雌、父親是雄、兩隻都活到繁殖、不是同一隻。
   2. 基因重組：從母親（父親）拿哪一份是隨機的（各約 50%）；不同基因座互相獨立（同一隻子代兩個基因座拿同一邊的比例約 50%）。
   3. 無性生殖：子代突變前的基因，和某一隻活到繁殖的親代完全相同。
   4. 突變只作用在基因：突變發生在子代算出表現型之前；實際突變率＝設定值（含污染的影響），突變大小＝設定值，平均約 0。
   5. 表現型只由基因決定：每隻蟲出生時，表現型＝該性狀 12 個等位基因效應值相加後限制範圍，沒有其他來源（本模型沒有設定環境對表現型的影響）。
   6. 出生後不會改變：每一步檢查所有個體的表現型；每代中途與結束時檢查整代所有個體的全部基因。所有個體都經過 mk 出生。
   7. 沒有「依環境需要」改變基因的機制：體色突變的方向和「親代往所在背景靠近的方向」無關；背景不同的左右兩區，突變平均都約為 0。
   8. 記錄用的包裝不會改變模擬：和沒有包裝的版本，同種子的每代記錄完全相同。
   用法：node tests/genetics.js [sim.js，預設 src/sim.js] */
const fs=require('fs'),path=require('path');
const F=process.argv[2]||path.join(__dirname,'../src/sim.js'),SRC=fs.readFileSync(F,'utf8');
let fail=0;const ok=(c,m)=>{console.log((c?'通過':'失敗')+'  '+m);if(!c)fail++};
const API=';return{P,DEF,setup,step,evt,bgAt,TK,LIM,L,NT,MS,MIDX,get gen(){return gen},get dead(){return dead},get hist(){return hist},get bugs(){return bugs}}';
/* 包裝：先照原本執行，再把結果交給 __HK 記錄（__HK 只讀不寫，也不呼叫 rng） */
const HOOK=';{const _g=gamete,_m=mutate,_k=mk;'
 +'gamete=function(mo,fa){const g=_g(mo,fa);__HK.gamete(mo,fa,g);return g};'
 +'mutate=function(g,rate,size){const pre=Float32Array.from(g);_m(g,rate,size);__HK.mutate(pre,g,rate,size)};'
 +'mk=function(g,x,y){const b=_k(g,x,y);__HK.mk(b);return b}}';
const plain=()=>new Function(SRC+API)();
const hooked=hk=>new Function('__HK',SRC+HOOK+API)(hk);
const EV={5:'bottleneck',8:'epidemic',11:'predator',14:'pollution',17:'flip',20:'heat'};
const CFGS=[
 ['預設（有天敵、有性生殖）',{}],['沒有天敵',{pred:0}],['左淺右深、沒有屏障',{bgL:15,bgR:85}],['左淺右深、有屏障',{bgL:15,bgR:85,wall:1,mig:.5}],
 ['無性生殖',{sexual:0}],['無性生殖、左淺右深',{sexual:0,bgL:15,bgR:85}],['污染 50（突變率加倍）',{pol:50}],['外地個體遷入（每代 5 隻）',{imm:5}],
 ['疾病＋暖化',{dis:50,warm:.2}],['指定選汰：方向性偏深',{selMode:1,selDir:1,selStr:60}],['性擇＋擇偶挑剔度',{sexSel:3,k0:2}],
 ['天敵很多',{pred:40,palt:1,ps0:2}],['突變幅度 2.5',{mutS:2.5}],['突變率 0',{mutR:0}],['依序觸發全部事件',{},true]];
const SEEDS=[1,2],G=41;
const cl=(x,a,b)=>x<a?a:x>b?b:x,MSV=Array.from(plain().MS);
const V={inh:0,par:0,asex:0,asexN:0,ph:0,chg:0,unseen:0,rate:0,size:0,order:0};
const PK={m:[0,0],f:[0,0],adj:[0,0],tr:[0,0],mf:[0,0]};
const MU=Array.from({length:6},()=>({n:0,s:0,ss:0}));
const DIR=[];let kidsS=0,kidsA=0,founders=0,fdBad=0,mutAll=0,alleAll=0,stepsChecked=0,bugsChecked=0;
const rateRows=[],dirRows=[];let sameAll=true;
for(const [name,cfg,events] of CFGS){
 let cMut=0,cAlle=0,cExpS=0,cVar=0;const cDir=[];
 for(const seed of SEEDS){
  let fr=0,tr=0,api,lastGam=null,lastMut=null,mapFor=null,amap=null,pending=new Map(),cur=null;
  const key=g=>Array.from(g).join(',');
  const hk={
   gamete(mo,fa,g){
    if(!(mo.sex===0&&fa.sex===1&&mo!==fa&&mo.alive&&fa.alive))V.par++;
    const L=api.L,pm=[],pf=[];
    for(let t=0;t<api.NT;t++)for(let j=0;j<L;j++){const o=t*2*L+2*j;
     const a=g[o],b=g[o+1];
     if(a!==mo.g[o]&&a!==mo.g[o+1])V.inh++;if(b!==fa.g[o]&&b!==fa.g[o+1])V.inh++;
     const im=mo.g[o]===mo.g[o+1]?-1:(a===mo.g[o]?0:1),jf=fa.g[o]===fa.g[o+1]?-1:(b===fa.g[o]?0:1);
     pm.push(im);pf.push(jf);if(im>=0)PK.m[im]++;if(jf>=0)PK.f[jf]++;
     if(im>=0&&jf>=0){PK.mf[1]++;if(im===jf)PK.mf[0]++}}
    for(let t=0;t<api.NT;t++)for(let j=0;j+1<L;j++){const x=pm[t*L+j],y=pm[t*L+j+1];if(x>=0&&y>=0){PK.adj[1]++;if(x===y)PK.adj[0]++}}
    for(let t=0;t+1<api.NT;t++){const x=pm[t*L],y=pm[(t+1)*L];if(x>=0&&y>=0){PK.tr[1]++;if(x===y)PK.tr[0]++}}
    lastGam={mo,g,pre:Float32Array.from(g)};kidsS++;
   },
   mutate(pre,g,rate,size){
    const P=api.P,exp=cl(P.mutR/100*(1+P.pol/50),0,.5);if(rate!==exp)V.rate++;if(size!==P.mutS)V.size++;cExpS+=exp*g.length;cVar+=exp*(1-exp)*g.length;
    let parent;
    if(lastGam&&lastGam.g===g){parent=lastGam.mo;for(let i=0;i<pre.length;i++)if(pre[i]!==lastGam.pre[i]){V.order++;break}}
    else{V.asexN++;kidsA++;if(mapFor!==api.bugs){mapFor=api.bugs;amap=new Map(api.bugs.filter(b=>b.alive).map(b=>[key(b.g),b]))}
     parent=amap.get(key(pre));if(!parent)V.asex++}
    const L2=2*api.L;
    for(let t=0;t<api.NT;t++)for(let i=0;i<L2;i++){const k=t*L2+i,d=g[k]-pre[k];cAlle++;alleAll++;
     if(d!==0){cMut++;mutAll++;const m=MU[t];if(P.mutS===1){m.n++;m.s+=d;m.ss+=d*d}
      if(t===0&&parent){const need=api.bgAt(parent.x)-parent.c,side=parent.x<api.MIDX?0:1;DIR.push([d,need,side]);cDir.push([d,need,side])}}}
    lastMut={g,pre};
   },
   mk(b){
    for(let t=0;t<api.NT;t++){let q=0;const o=t*2*api.L;for(let i=0;i<2*api.L;i++)q+=b.g[o+i];
     if(b[api.TK[t]]!==cl(q,api.LIM[t][0],api.LIM[t][1]))V.ph++}
    if(!(lastMut&&lastMut.g===b.g)){founders++;fr++}
    pending.set(b,{g:Float32Array.from(b.g),ph:api.TK.map(k=>b[k])});
   }};
  api=hooked(hk);
  const run=x=>{Object.assign(x.P,x.DEF,cfg);x.P.seed=seed;x.setup()};
  run(api);cur=pending;pending=new Map();
  const same=(b,s,full)=>{if(!s)return false;for(let t=0;t<api.NT;t++)if(b[api.TK[t]]!==s.ph[t])return false;
   if(full){for(let i=0;i<s.g.length;i++)if(b.g[i]!==s.g[i])return false}return true};
  let last=api.gen,st=0;
  while(api.gen<G&&!api.dead){
   if(events&&api.gen!==last){last=api.gen;if(EV[api.gen])api.evt(EV[api.gen])}
   const before=api.bugs,g0=api.gen;api.step(.1);st++;
   if(api.gen!==g0){
    for(const b of before){bugsChecked++;if(!cur.has(b))V.unseen++;else if(!same(b,cur.get(b),true))V.chg++}
    if(api.bugs.length!==pending.size)V.unseen++;for(const b of api.bugs)if(!pending.has(b))V.unseen++;
    cur=pending;pending=new Map();st=0;tr++;
   }else{stepsChecked++;const full=st===50;for(const b of api.bugs)if(!same(b,cur.get(b),full))V.chg++}
  }
  if(fr!==api.P.n+api.P.imm*tr)fdBad++;
  /* 8. 和沒有包裝的版本比較 */
  const p=plain();run(p);let l2=p.gen;
  while(p.gen<G&&!p.dead){if(events&&p.gen!==l2){l2=p.gen;if(EV[p.gen])p.evt(EV[p.gen])}p.step(.1)}
  if(JSON.stringify(p.hist)!==JSON.stringify(api.hist)){sameAll=false;console.log('      不同：',name,'種子',seed)}
 }
 rateRows.push([name,cExpS/cAlle,cMut/cAlle,cAlle,cMut,cExpS,cVar]);
 const sd=a=>{const n=a.length,m=a.reduce((s,x)=>s+x,0)/n;return Math.sqrt(a.reduce((s,x)=>s+(x-m)**2,0)/(n-1))};
 if(cDir.length>50){const d=cDir.map(x=>x[0]),nd=cDir.map(x=>x[1]);const md=d.reduce((s,x)=>s+x,0)/d.length,mn=nd.reduce((s,x)=>s+x,0)/nd.length;
  let sxy=0,sxx=0,syy=0;for(const [a,b] of cDir){sxy+=(a-md)*(b-mn);sxx+=(a-md)**2;syy+=(b-mn)**2}
  const sideM=[0,1].map(k=>{const a=cDir.filter(x=>x[2]===k).map(x=>x[0]);return a.length>30?{n:a.length,m:a.reduce((s,x)=>s+x,0)/a.length,z:(a.reduce((s,x)=>s+x,0)/a.length)/(sd(a)/Math.sqrt(a.length))}:null});
  dirRows.push([name,cDir.length,sxy/Math.sqrt(sxx*syy),md,sd(d),sideM,cfg])}
}
const z=(k,n)=>(k/n-.5)/Math.sqrt(.25/n);
console.log(`\n      ${CFGS.length} 種設定 × ${SEEDS.length} 個種子 × 到第 ${G} 代：有性生殖子代 ${kidsS} 隻、無性生殖子代 ${kidsA} 隻、起始與遷入個體 ${founders} 隻；`
 +`每一步檢查表現型 ${stepsChecked} 次，世代結束時檢查 ${bugsChecked} 隻個體的全部基因`);
ok(V.inh===0&&V.par===0,`1. 有性生殖：子代每個基因座一份來自母親的兩份之一、一份來自父親的兩份之一（違反 ${V.inh} 次）；父母一雌一雄、都活到繁殖、不是同一隻（違反 ${V.par} 次）`);
const pm=PK.m[0]/(PK.m[0]+PK.m[1]),pf=PK.f[0]/(PK.f[0]+PK.f[1]);
const zs=[z(PK.m[0],PK.m[0]+PK.m[1]),z(PK.f[0],PK.f[0]+PK.f[1]),z(PK.adj[0],PK.adj[1]),z(PK.tr[0],PK.tr[1]),z(PK.mf[0],PK.mf[1])];
ok(zs.every(x=>Math.abs(x)<4),`2. 重組是隨機的：拿母親第 1 份的比例 ${pm.toFixed(4)}、父親 ${pf.toFixed(4)}（預期 0.5）；`
 +`同一隻子代相鄰基因座拿同一邊 ${(PK.adj[0]/PK.adj[1]).toFixed(4)}、不同性狀的基因座 ${(PK.tr[0]/PK.tr[1]).toFixed(4)}、母方與父方 ${(PK.mf[0]/PK.mf[1]).toFixed(4)}（預期 0.5，互相獨立）；z 值 ${zs.map(x=>x.toFixed(1)).join('／')}`);
ok(V.asexN>0&&V.asex===0,`3. 無性生殖：${V.asexN} 隻子代突變前的基因都和某一隻活到繁殖的親代完全相同（找不到的 ${V.asex} 隻）`);
const rz=rateRows.map(([n,e,o,N,k,es,va])=>va===0?(k===0?0:99):(k-es)/Math.sqrt(va));
ok(V.rate===0&&V.size===0&&V.order===0&&fdBad===0&&rz.every(x=>Math.abs(x)<4),`4. 突變只作用在子代的基因：組合好的基因直接交給突變、突變後才算表現型（順序不符 ${V.order} 次）；沒有經過突變就出生的只有起始個體與外地遷入個體，數量都和設定相符（不符 ${fdBad} 次）；每次呼叫的突變率與突變幅度都等於設定（不符 ${V.rate}／${V.size} 次）；實際突變率：`
 +rateRows.map(([n,e,o])=>`${n} ${(o*100).toFixed(2)}%（設定 ${(e*100).toFixed(2)}%）`).join('、')+'（「依序觸發全部事件」中途有污染事件，設定值是各代的加權平均）');
const mz=MU.map(m=>m.n?(m.s/m.n)/Math.sqrt((m.ss/m.n)/m.n):0),msd=MU.map(m=>Math.sqrt(m.ss/m.n));
const NM=['體色','速度','體型','抗病力','鮮豔度','挑剔度'];
ok(mz.every(x=>Math.abs(x)<4)&&msd.every((s,t)=>Math.abs(s/MSV[t]-1)<.05),'   突變大小（突變幅度 1 的設定），變大、變小機會相同：'+NM.map((n,t)=>`${n} 平均 ${(MU[t].s/MU[t].n).toFixed(4)}、標準差 ${msd[t].toFixed(3)}（設定 ${MSV[t]}）`).join('；'));
ok(V.ph===0,`5. 每隻蟲出生時的表現型＝基因效應值加總後限制範圍（不符 ${V.ph} 次）：同樣的基因一定得到同樣的表現型，模型沒有設定環境對表現型的影響`);
ok(V.chg===0&&V.unseen===0,`6. 出生後基因與表現型都沒有改變（改變 ${V.chg} 次）；所有個體都經過出生程序 mk 產生（例外 ${V.unseen} 次）`);
const dn=DIR.length,dm=DIR.reduce((s,x)=>s+x[0],0)/dn,dnm=DIR.reduce((s,x)=>s+x[1],0)/dn;let sxy=0,sxx=0,syy=0;for(const [a,b] of DIR){sxy+=(a-dm)*(b-dnm);sxx+=(a-dm)**2;syy+=(b-dnm)**2}
const r=sxy/Math.sqrt(sxx*syy),rz2=r*Math.sqrt(dn);
const grp=f=>{const a=DIR.filter(f).map(x=>x[0]),n=a.length,m=a.reduce((s,x)=>s+x,0)/n,s=Math.sqrt(a.reduce((q,x)=>q+(x-m)**2,0)/(n-1));return{n,m,z:m/(s/Math.sqrt(n))}};
const up=grp(x=>x[1]>10),dw=grp(x=>x[1]<-10);
const LR=dirRows.filter(x=>x[6].bgL!==undefined&&x[6].bgL!==x[6].bgR);
ok(Math.abs(rz2)<4&&Math.abs(up.z)<4&&Math.abs(dw.z)<4&&LR.every(x=>x[5].every(q=>q&&Math.abs(q.z)<4)),`7. 沒有依環境需要改變基因：體色突變 ${dn} 次，突變方向和「往背景靠近的方向」的相關係數 r＝${r.toFixed(4)}；`
 +`親代比背景淺 10 以上（需要變深）時突變平均 ${up.m.toFixed(3)}（${up.n} 次），比背景深 10 以上（需要變淺）時 ${dw.m.toFixed(3)}（${dw.n} 次），都約為 0；左右背景不同時（左 15、右 85），兩區的體色突變平均：`+LR.map(x=>`${x[0]} 左 ${x[5][0].m.toFixed(3)}、右 ${x[5][1].m.toFixed(3)}`).join('；'));
for(const [n,c,rr,md,s] of dirRows)if(/左淺右深|預設|無性生殖$/.test(n))console.log(`      ${n}：體色突變 ${c} 次，相關係數 ${rr.toFixed(3)}，平均 ${md.toFixed(3)}，標準差 ${s.toFixed(2)}`);
ok(sameAll,`8. 記錄用的包裝沒有改變模擬：${CFGS.length*SEEDS.length} 次模擬的每代記錄和原版完全相同`);
console.log(fail?`共 ${fail} 項失敗`:'全部通過');process.exit(fail?1:0);
