/* 量測版核心：讀取 src/sim.js 原文，只插入「讀取並記錄」的指令（不呼叫隨機數、不改任何狀態），用來取得出生、死亡、性狀標準差、跨區交配計數。
   使用前用 checkEquivalence() 證明每代記錄和原版完全相同。 */
const fs=require('fs'),path=require('path');
const ORIG=fs.readFileSync(path.join(__dirname,'../../src/sim.js'),'utf8');
function patch(src){
 let s=src;const rep=(a,b)=>{if(s.split(a).length!==2)throw new Error('patch point not unique: '+a.slice(0,60));s=s.replace(a,b)};
 rep("let lastVis=NaN,","let XB=null,lastVis=NaN,");
 rep(" epi=false;\n lastSurvS=[0,0];",
  " epi=false;\n {let ne=0,nd=0,ka=0;for(const b of bugs){if(!b.alive)continue;ka++;ne+=b.eat;nd+=(.4+.6*b.z*b.v*b.v)*(1+.3*b.r)}XB={g:gen,n0,nAlive,surv:surv.length,dc:{...dc},eatMean:ka?ne/ka:NaN,needMean:ka?nd/ka:NaN,nFood,foodLeft:foods.reduce((a,f)=>a+(f.dead?0:1),0)};}\n lastSurvS=[0,0];");
 rep(" if(P.wall&&P.mig>0)for(const kd of kids)",
  " XB.births=kids.length;XB.N=N;XB.cap=Math.round(P.K*1.5);XB.nEv=nEv;XB.cross=cross;XB.fL=fL;XB.mL=mL;XB.Es=nEv?eSp/nEv:NaN;XB.noMate=noMate;XB.RI=lastRI;XB.RIs=lastRIs;XB.rin=lastRIn;XB.risn=lastRIsn;XB.sexual=P.sexual;XB.wall=P.wall;\n if(P.wall&&P.mig>0)for(const kd of kids)");
 rep(" /* 區域滅絕：上一代這一區還有蟲",
  " {const HH=hist[hist.length-1];for(const k of ['v','z','r','o','k','c'])HH['sd_'+k]=sdev(bugs,k);HH.needC=bugs.length?bugs.reduce((a,b)=>a+(.4+.6*b.z*b.v*b.v)*(1+.3*b.r),0)/bugs.length:NaN;if(XB){HH.br=XB;XB=null}}\n /* 區域滅絕：上一代這一區還有蟲");
 return s;
}
const API=";return{P,DEF,MS,setup,step,colorStats,get gen(){return gen},get dead(){return dead},get hist(){return hist},get bugs(){return bugs},get snaps(){return snaps},get preds(){return preds},get regExt(){return regExt}}";
const INSTR=patch(ORIG);
exports.makeOrig=()=>new Function(ORIG+API)();
exports.make=()=>new Function(INSTR+API)();
const ORIGKEYS=null;
exports.checkEquivalence=function(){
 const cfgs=[{},{pred:0},{bgL:15,bgR:85},{bgL:15,bgR:85,wall:1,mig:.5},{sexual:0},{selMode:3,selStr:60,pred:0},{dis:50,warm:.1},{n:40,K:60}];let ok=true,checked=0;
 for(const cfg of cfgs)for(const seed of [1,2]){
  const a=exports.makeOrig(),b=exports.make();
  for(const x of [a,b]){Object.assign(x.P,x.DEF,cfg);x.P.seed=seed;x.setup();while(x.gen<31&&!x.dead)x.step(.1)}
  const strip=h=>h.map(r=>{const o={};for(const k in r)if(!k.startsWith('sd_')&&k!=='needC'&&k!=='br')o[k]=r[k];return o});
  if(JSON.stringify(strip(a.hist))!==JSON.stringify(strip(b.hist))||JSON.stringify(a.bugs.map(x=>Array.from(x.g)))!==JSON.stringify(b.bugs.map(x=>Array.from(x.g)))){ok=false;console.log('不同：',JSON.stringify(cfg),seed)}
  checked++}
 return{ok,checked};
};
if(require.main===module){const r=exports.checkEquivalence();console.log(r.ok?`量測版與原版完全相同（${r.checked} 組設定×種子，各 30 代，含每代記錄與最後所有個體的基因）`:'量測版與原版不同！')}
