/* 新舊網頁用相同的種子與設定跑，結果必須完全相同（V2.2.2 新增，需要 playwright）。
   用法：node tests/page_same.js <舊版 index.html> [新版，預設 index.html]
   1. 背景運算用的 runOne：多種設定 × 2 個種子 × 40 次繁殖，回傳的每代摘要與最後體色分布完全相同。
   2. 主畫面的模擬（setup＋step）：同樣的設定與種子，每代記錄 hist 完全相同。
   3. 「複製數據」的 CSV：資料列完全相同；列出欄位名稱有改的欄位。
   4. 天擇比較實驗（Web Worker，3 個種子 × 20 代）：結果完全相同；CSV 資料列完全相同。 */
const path=require('path');
let chromium;try{({chromium}=require('playwright'))}catch(e){console.log('需要 playwright（npm i playwright）');process.exit(2)}
const oldF=process.argv[2],newF=process.argv[3]||path.join(__dirname,'../index.html');
if(!oldF){console.log('用法：node tests/page_same.js <舊版 index.html> [新版]');process.exit(2)}
let fail=0;const ok=(c,m)=>{console.log((c?'通過':'失敗')+'  '+m);if(!c)fail++};
const CFGS=[['預設',{}],['沒有天敵',{pred:0}],['左淺右深、有屏障',{bgL:15,bgR:85,wall:1,mig:.5}],['左淺右深、沒有屏障',{bgL:15,bgR:85}],
 ['無性生殖',{sexual:0}],['指定選汰：穩定性',{selMode:2,selStr:60,selOpt:50}],['指定選汰：分裂性',{selMode:3,selStr:60,selOpt:50,cv:10}],
 ['外地個體遷入',{imm:5}],['污染＋疾病',{pol:50,dis:50}],['性擇＋擇偶挑剔度',{sexSel:3,k0:2}]];
(async()=>{
 const b=await chromium.launch();const ctx=await b.newContext({viewport:{width:1100,height:1000}});await ctx.grantPermissions(['clipboard-read','clipboard-write']);
 const open=async f=>{const p=await ctx.newPage();const errs=[];p.on('pageerror',e=>errs.push(e.message));await p.goto('file://'+path.resolve(f));await p.waitForTimeout(400);return{p,errs}};
 const O=await open(oldF),N=await open(newF);
 const ver=async x=>x.p.$eval('h1 small',e=>e.textContent);console.log(`      舊版 ${await ver(O)}，新版 ${await ver(N)}`);
 /* 1. runOne */
 let s1=true,n1=0;
 for(const [name,cfg] of CFGS)for(const seed of [1,2]){
  const f=([c,s])=>JSON.stringify(runOne({...DEF,...c},s,40));
  const a=await O.p.evaluate(f,[cfg,seed]),c=await N.p.evaluate(f,[cfg,seed]);n1++;
  if(a!==c){s1=false;console.log('      不同：',name,seed)}}
 ok(s1,`1. 背景運算 runOne：${n1} 次（${CFGS.length} 種設定 × 2 個種子 × 40 次繁殖）的每代摘要與最後體色分布完全相同`);
 /* 2＋3. 主畫面模擬與 CSV */
 let s2=true,s3=true,n2=0,renamed=new Set();
 for(const [name,cfg] of CFGS)for(const seed of [1,2]){
  const f=([c,s])=>{Object.assign(P,DEF,c);P.seed=s;setup();while(gen<41&&!dead)step(.1);return JSON.stringify(hist)};
  const a=await O.p.evaluate(f,[cfg,seed]),c=await N.p.evaluate(f,[cfg,seed]);n2++;
  if(a!==c){s2=false;console.log('      不同：',name,seed)}
  const csv=async x=>{await x.p.click('#copy');await x.p.waitForTimeout(80);return x.p.evaluate(()=>navigator.clipboard.readText())};
  const ca=(await csv(O)).trim().split('\n'),cc=(await csv(N)).trim().split('\n');
  if(ca.length!==cc.length||ca.slice(1).join('\n')!==cc.slice(1).join('\n')){s3=false;console.log('      CSV 不同：',name,seed)}
  const ha=ca[0].split(','),hc=cc[0].split(',');if(ha.length!==hc.length)s3=false;ha.forEach((h,i)=>{if(h!==hc[i])renamed.add(h+' → '+hc[i])});
 }
 ok(s2,`2. 主畫面的模擬：${n2} 次的每代記錄完全相同`);
 ok(s3,`3. 「複製數據」CSV：${n2} 次的資料列完全相同、欄位數相同；改名的欄位：${[...renamed].join('；')||'無'}`);
 /* 4. 天擇比較實驗 */
 const cmp=async x=>{await x.p.evaluate(()=>{Object.assign(P,DEF);syncUI()});await x.p.fill('#cmpN','3');await x.p.fill('#cmpG','20');await x.p.click('#cmpGo');
  await x.p.waitForFunction(()=>!cmpState.worker&&cmpState.res&&cmpState.res.every(r=>r.length===3),null,{timeout:300000});
  const res=await x.p.evaluate(()=>JSON.stringify(cmpState.res));await x.p.click('#cmpCsv');await x.p.waitForTimeout(150);
  const t=await x.p.evaluate(()=>navigator.clipboard.readText());return{res,csv:t.trim().split('\n')}};
 const a=await cmp(O),c=await cmp(N);
 const hr=[];a.csv[0].split(',').forEach((h,i)=>{const k=c.csv[0].split(',')[i];if(h!==k)hr.push(h+' → '+k)});
 ok(a.res===c.res&&a.csv.length===c.csv.length&&a.csv.slice(1).join('\n')===c.csv.slice(1).join('\n'),
  `4. 天擇比較實驗（4 種條件 × 3 個種子 × 20 代）：結果與 CSV 資料列（${c.csv.length-1} 列）完全相同；改名的欄位：${hr.join('；')||'無'}`);
 ok(!O.errs.length&&!N.errs.length,'兩版網頁都沒有 JavaScript 錯誤'+(O.errs.length+N.errs.length?'：'+[...O.errs,...N.errs].join('｜'):''));
 await b.close();console.log(fail?`共 ${fail} 項失敗`:'全部通過');process.exit(fail?1:0);
})();
