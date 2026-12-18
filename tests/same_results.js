/* 確認「只改文字」的版本沒有改變模擬結果。
   用法：node tests/same_results.js <舊版 sim.js> [新版 sim.js，預設 src/sim.js]
   1. 程式碼：去掉區塊註解、把舊名稱換成新名稱後，兩份程式必須一字不差。
   2. 模擬：多種設定 × 多個種子（含事件、滅絕、區域滅絕、天敵滅絕、三種指定選汰、屏障、無性生殖），
      每代記錄、每代個體快照、最後所有個體的基因、天敵、事件記錄、區域滅絕與滅絕報告，必須完全相同
      （滅絕報告的文字只允許舊名稱換成新名稱）。 */
const fs=require('fs'),path=require('path');
const oldF=process.argv[2],newF=process.argv[3]||path.join(__dirname,'../src/sim.js');
if(!oldF){console.log('用法：node tests/same_results.js <舊版 sim.js> [新版 sim.js]');process.exit(2)}
const RENAME=[['人為天擇','指定選汰']];
const norm=s=>{for(const [a,b] of RENAME)s=s.split(a).join(b);return s};
const OLD=fs.readFileSync(oldF,'utf8'),NEW=fs.readFileSync(newF,'utf8');
let fail=0;const ok=(c,m)=>{console.log((c?'通過':'失敗')+'  '+m);if(!c)fail++};
/* 1. 程式碼比對 */
const strip=s=>norm(s.replace(/\/\*[\s\S]*?\*\//g,'')).split('\n').map(l=>l.trimEnd()).filter(l=>l.trim()).join('\n');
ok(strip(OLD)===strip(NEW),'去掉註解、換掉舊名稱後，程式碼完全相同');
/* 2. 模擬比對 */
const API=";return{P,DEF,setup,step,evt,get gen(){return gen},get dead(){return dead},get hist(){return hist},get bugs(){return bugs},get snaps(){return snaps},get preds(){return preds},get evlog(){return evlog},get regExt(){return regExt},get predExt(){return predExt},get extinct(){return extinct}}";
const mk=src=>()=>new Function(src+API)();
const A=mk(OLD),B=mk(NEW);
const EV={5:'bottleneck',8:'epidemic',11:'predator',14:'pollution',17:'flip',20:'heat'};
const CFGS=[
 ['預設',{}],['沒有天敵',{pred:0}],['天敵數量固定',{predOn:0,pred:6}],
 ['左淺右深、沒有屏障',{bgL:15,bgR:85}],['左淺右深、有屏障',{bgL:15,bgR:85,wall:1,mig:.5}],
 ['無性生殖',{sexual:0}],['性擇＋擇偶挑剔度',{sexSel:3,k0:2}],
 ['指定選汰：方向性偏深',{selMode:1,selDir:1,selStr:60,pred:0}],['指定選汰：方向性偏淺',{selMode:1,selDir:-1,selStr:60}],
 ['指定選汰：穩定性',{selMode:2,selStr:60,selOpt:50}],['指定選汰：分裂性',{selMode:3,selStr:60,selOpt:50,cv:10}],
 ['疾病＋暖化',{dis:50,warm:.2}],['食物極少（會滅絕）',{K:100,rain:20,hab:30}],
 ['高溫＋疾病（會滅絕）',{T:36,dis:100,r0:0}],['指定選汰很強（會滅絕）',{selMode:2,selStr:100,K:100,rain:30}],
 ['天敵很多',{pred:40,palt:1,ps0:2}],['天敵沒有替代食物（天敵可能滅絕）',{palt:0,pred:3}],
 ['小族群',{n:40,K:60}],['依序觸發全部事件',{},true]];
let runs=0,gens=0;
for(const [name,cfg,events] of CFGS)for(const seed of [1,2,3]){
 const sims=[A(),B()];
 for(const x of sims){Object.assign(x.P,x.DEF,cfg);x.P.seed=seed;x.setup();let last=x.gen;
  while(x.gen<=40&&!x.dead){if(events&&x.gen!==last){last=x.gen;if(EV[x.gen])x.evt(EV[x.gen])}x.step(.1)}}
 const [a,b]=sims;const snap=x=>JSON.stringify(x.snaps.map(s=>s&&{x:Array.from(s.x),c:Array.from(s.c),bm:Array.from(s.bm),bn:Array.from(s.bn)}));
 const same=JSON.stringify(a.hist)===JSON.stringify(b.hist)&&snap(a)===snap(b)
  &&JSON.stringify(a.bugs.map(q=>[Array.from(q.g),q.x,q.y,q.sex,q.alive]))===JSON.stringify(b.bugs.map(q=>[Array.from(q.g),q.x,q.y,q.sex,q.alive]))
  &&JSON.stringify(a.preds)===JSON.stringify(b.preds)&&JSON.stringify(a.evlog)===JSON.stringify(b.evlog)
  &&JSON.stringify(a.regExt)===JSON.stringify(b.regExt)&&JSON.stringify(a.predExt)===JSON.stringify(b.predExt)
  &&norm(JSON.stringify(a.extinct))===JSON.stringify(b.extinct);
 runs++;gens+=a.hist.length;
 if(!same){fail++;console.log('失敗  不同：',name,'種子',seed)}
 if(seed===1)console.log(`      ${name}：到第 ${a.hist.at(-1).gen} 代${a.dead?'（滅絕）':''}；區域滅絕紀錄 ${a.regExt.length}、天敵滅絕 ${a.predExt.length}、事件 ${a.evlog.length}${a.extinct?'；滅絕報告：'+b.extinct.direct.slice(0,30)+'…':''}`);
}
ok(fail===0,`${runs} 次模擬（${CFGS.length} 種設定 × 3 個種子，共 ${gens} 代）的記錄、快照、基因、天敵、事件與滅絕報告完全相同`);
console.log(fail?`共 ${fail} 項失敗`:'全部通過');process.exit(fail?1:0);
