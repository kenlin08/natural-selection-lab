/* V2.2.2 研究數據的量測版（只讀不寫）。
   讀 src/sim.js 原文，只插入三種記錄（寫進 __R，不呼叫隨機數、不改任何狀態）：
   1. 遷徙次數：有屏障時，被移到另一側的子代 +1。
   2. 這一代成功交配的配對數（nEv）與跨區配對數（cross）。
   3. 突變計數：把 mutate 包一層，數每隻子代被改變的等位基因數（全部、體色基因座）。
   verify() 用多種設定證明：每代記錄與最後所有個體的基因都和原版完全相同。 */
const fs=require('fs'),path=require('path');
const ORIG=fs.readFileSync(path.join(__dirname,'../../src/sim.js'),'utf8');
const API=";return{P,DEF,setup,step,L,NT,get gen(){return gen},get dead(){return dead},get hist(){return hist},get bugs(){return bugs},get preds(){return preds}}";
function patch(src){
 let s=src;const rep=(a,b)=>{if(s.split(a).length!==2)throw new Error('patch point not unique: '+a.slice(0,60));s=s.replace(a,b)};
 rep("if(P.wall&&P.mig>0)for(const kd of kids)if(rng()<P.mig/100){",
     "__R.cross+=cross;__R.nEv+=nEv;\n if(P.wall&&P.mig>0)for(const kd of kids)if(rng()<P.mig/100){__R.mig++;");
 return s+";{const _m=mutate;mutate=function(g,rate,size){const pre=Float32Array.from(g);_m(g,rate,size);let a=0,c=0;for(let i=0;i<g.length;i++)if(g[i]!==pre[i]){a++;if(i<2*L)c++}__R.mutA+=a;__R.mutC+=c;__R.mutKids++}}";
}
const INSTR=patch(ORIG);
const newR=()=>({mig:0,cross:0,nEv:0,mutA:0,mutC:0,mutKids:0});
exports.makeOrig=()=>new Function(ORIG+API)();
exports.make=R=>new Function('__R',INSTR+API)(R);
/* 網頁記錄中「上一代」的欄位：第 g 列記的是第 g−1 代發生的事 */
const LAG=['sel','nomate','RI','rin','RIs','risn','pred','starve','heat','sick','pborn','pdied'];
const CBIN=20,ABIN0=-30,ABINW=2,ABINN=35;
function colorHist(bugs){const h=new Array(CBIN).fill(0);for(const b of bugs){h[Math.min(CBIN-1,Math.floor(b.c/5))]++}return h}
function alleleHist(bugs,L){const h=new Array(ABINN).fill(0);let lo=0,hi=0,s=0,ss=0,n=0;
 for(const b of bugs)for(let i=0;i<2*L;i++){const a=b.g[i];s+=a;ss+=a*a;n++;const k=Math.floor((a-ABIN0)/ABINW);if(k<0)lo++;else if(k>=ABINN)hi++;else h[k]++}
 const m=n?s/n:NaN;return{h,lo,hi,mean:m,sd:n>1?Math.sqrt(Math.max(0,(ss-n*m*m)/(n-1))):NaN,n}}
/* 跑一個種子：cfg＝設定，G＝繁殖次數（記錄第 0…G 代），opt.removeWallAt＝在第幾代開始時移除屏障，opt.distGens＝要讀取分布的世代 */
exports.runOne=function(cfg,seed,G,opt={}){
 const R=newR(),x=exports.make(R);Object.assign(x.P,x.DEF,cfg);x.P.seed=seed;x.setup();
 const dg=opt.distGens||[0,25,50,75,100],ev=[],wallDuring=[],dist={};let extinctAt=null;
 const take=t=>{if(dg.includes(t))dist[t]={color:colorHist(x.bugs),allele:alleleHist(x.bugs,x.L),n:x.bugs.length}};
 take(0);
 while(!x.dead&&x.gen-1<G){
  const t=x.gen-1;
  if(opt.removeWallAt!==undefined&&t>=opt.removeWallAt&&x.P.wall)x.P.wall=0;
  wallDuring[t]=x.P.wall?1:0;
  x.step(.1);
  if(x.gen-1!==t){ev[t]={...R};Object.assign(R,newR());take(x.gen-1)}
 }
 if(x.dead)extinctAt=x.gen-1;
 const H=x.hist,rows=[];
 for(let t=0;t<H.length&&t<=G;t++){
  const r={t,...H[t]};for(const k of LAG)r[k]=t+1<H.length?H[t+1][k]:null;
  Object.assign(r,ev[t]||{mig:null,cross:null,nEv:null,mutA:null,mutC:null,mutKids:null});
  r.wallDuring=wallDuring[t]===undefined?null:wallDuring[t];
  rows.push(r);
 }
 return{seed,cfg,P:{...x.P},rows,dist,extinctAt,G};
};
exports.verify=function(){
 const cfgs=[{pred:0},{pred:0,selMode:1,selDir:1,selStr:50},{pred:0,selMode:2,selOpt:50,selStr:50},{pred:0,selMode:3,selOpt:50,selStr:50},{},
  {n:50,K:100,pred:0,mutR:0,tv:0},{n:300,K:300,pred:0,mutR:0,tv:0},{bgL:15,bgR:85,wall:1,mig:.5},{bgL:15,bgR:85},{mutR:0}];
 let ok=true,checked=0;
 for(const cfg of cfgs)for(const seed of [501,502]){
  const a=exports.makeOrig(),b=exports.make(newR());
  for(const x of [a,b]){Object.assign(x.P,x.DEF,cfg);x.P.seed=seed;x.setup();while(x.gen<31&&!x.dead){if(cfg.wall&&x.gen>=21)x.P.wall=0;x.step(.1)}}
  if(JSON.stringify(a.hist)!==JSON.stringify(b.hist)||JSON.stringify(a.bugs.map(q=>Array.from(q.g)))!==JSON.stringify(b.bugs.map(q=>Array.from(q.g)))){ok=false;console.log('不同：',JSON.stringify(cfg),seed)}
  checked++}
 return{ok,checked};
};
if(require.main===module){const r=exports.verify();console.log(r.ok?`量測版與原版完全相同（${r.checked} 組設定×種子，各 30 代，含屏障移除；比對每代記錄與最後所有個體的基因）`:'量測版與原版不同！');process.exit(r.ok?0:1)}
