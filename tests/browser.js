/* 瀏覽器測試（Chromium，playwright）：載入 index.html，檢查控制項、快速實驗、事件、播放、圖表與放大面板、CSV、天擇比較實驗，
   以及 V2.2.1 的改名與「上一代」標示、V2.2.2 的遺傳用語（表現型／遺傳效應值），最後確認網頁裡的模擬和 data/compare_results.csv 完全相同。
   用法：node tests/browser.js [存放截圖的資料夾]（不給資料夾就不存截圖） */
const path=require('path'),fs=require('fs');
let chromium;try{({chromium}=require('playwright'))}catch(e){console.log('需要 playwright（npm i playwright）');process.exit(2)}
const {make}=require('../src/lib.js');
const PAGE='file://'+path.join(__dirname,'../index.html'),SHOT=process.argv[2];
let fail=0;const ok=(c,m)=>{console.log((c?'通過':'失敗')+'  '+m);if(!c)fail++};
const shot=async(p,name)=>{if(SHOT){fs.mkdirSync(SHOT,{recursive:true});await p.screenshot({path:path.join(SHOT,name)})}};
(async()=>{
 const b=await chromium.launch();const ctx=await b.newContext({viewport:{width:1100,height:1000}});await ctx.grantPermissions(['clipboard-read','clipboard-write']);
 const p=await ctx.newPage();const errs=[];p.on('pageerror',e=>errs.push('pageerror '+e.message));p.on('console',m=>{if(m.type()==='error')errs.push(m.text())});
 await p.goto(PAGE);await p.waitForTimeout(400);
 for(const d of await p.$$('details'))await d.evaluate(e=>e.open=true);

 /* 1. 控制項 */
 const bad=await p.evaluate(()=>{const bad=[];
  for(const el of document.querySelectorAll('#settings input[type=range]')){const k=el.id.slice(2),v=+el.max;el.value=v;el.dispatchEvent(new Event('input'));if(P[k]!==v)bad.push(k)}
  for(const el of document.querySelectorAll('#settings select')){const k=el.id.slice(2);for(const o of el.options){el.value=o.value;el.dispatchEvent(new Event('change'));if(P[k]!==+o.value)bad.push(k+'='+o.value)}}
  const s=document.querySelector('#i_seed');s.value='42';s.dispatchEvent(new Event('input'));if(P.seed!==42)bad.push('seed');
  for(const t of document.querySelectorAll('#settings button.tg')){const k=t.id.slice(2),b0=P[k];t.click();if(P[k]===b0)bad.push(k)}
  Object.assign(P,DEF);syncUI();return bad});
 ok(!bad.length,'所有滑桿、下拉選單、開關與種子輸入都正確寫入設定'+(bad.length?'：'+bad.join(','):''));

 /* 2. 改名 */
 const body=await p.evaluate(()=>document.body.innerText+document.querySelector('#settings').innerText);
 ok(!body.includes('人為天擇'),'頁面上沒有「人為天擇」');
 ok(body.includes('指定存活率選汰（依體色）')&&body.includes('這不是人工育種（人擇）'),'設定區塊名為「指定存活率選汰（依體色）」，並說明不是人工育種');
 const presets=await p.$$eval('#presets button',bs=>bs.map(b=>b.textContent));
 ok(['指定選汰：方向性（偏深）','指定選汰：方向性（偏淺）','指定選汰：穩定性','指定選汰：分裂性'].every(t=>presets.includes(t)),'快速實驗按鈕改用「指定選汰」，保留方向性、穩定性、分裂性');

 /* 3. 快速實驗、事件、播放 */
 for(const t of presets){await p.click(`#presets button:text-is("${t}")`);await p.evaluate(()=>{for(let i=0;i<300;i++)step(.1);draw();renderAll()})}
 ok(true,`快速實驗按鈕 ${presets.length} 個都執行過`);
 await p.click('#presets button:text-is("基準組")');
 const evs=await p.$$eval('#events button',bs=>bs.map(b=>b.textContent));
 for(const t of evs){await p.click(`#events button:text-is("${t}")`);await p.evaluate(()=>{for(let i=0;i<150;i++)step(.1);draw();renderAll()})}
 ok(evs.length===6,`事件按鈕 ${evs.length} 個都執行過`);
 await p.click('#play');await p.click('[data-s="100"]');await p.waitForTimeout(2500);await p.click('#play');
 ok(await p.evaluate(()=>gen>20),'即時播放正常（到第 '+await p.evaluate(()=>gen)+' 代）');

 /* 4. 「上一代」標示：死因圖、交配指數圖、狀態列、CSV */
 await p.evaluate(()=>{Object.assign(P,DEF,{selMode:2,selStr:60,selOpt:50,seed:1});setup();while(!dead&&gen<41)step(.1);syncUI();draw();renderAll()});
 const lab=await p.evaluate(()=>{const die=CH.find(d=>d.id==='die'),spec=CH.find(d=>d.id==='spec');
  return{dieT:die.t,dieCap:die.cv.parentElement.querySelector('.ccap').textContent,specCap:spec.cv.parentElement.querySelector('.ccap').textContent,specL:spec.s.map(s=>s.l),st1:document.querySelector('#stat').children[1].textContent,st3:document.querySelector('#stat').children[3].textContent,g:gen}});
 ok(lab.dieT==='上一代的死因（隻）'&&lab.dieCap.includes('第 g−1 代'),'死因圖改名「上一代的死因」並說明世代');
 ok(lab.specCap.includes('第 g−1 代')&&lab.specL[1].includes('上一代')&&lab.specL[2].includes('上一代')&&lab.specL[0].includes('本代'),'交配指數圖標示「上一代」、η² 標示「本代」');
 ok(lab.st1.startsWith(`上一代（第 ${lab.g-1} 代）`)&&lab.st1.includes('指定選汰'),'狀態列寫出上一代的世代：'+lab.st1.slice(0,40)+'…');
 ok(lab.st3.startsWith('指定選汰：穩定性'),'狀態列的指定選汰說明：'+lab.st3.slice(0,30)+'…');
 await p.click('[data-z="die"]');await p.$eval('#mgen',e=>{e.value=9;e.dispatchEvent(new Event('input'))});
 const zi=await p.$eval('#minfo',e=>e.innerText);ok(zi.includes('第 10 代的數值，是第 9 代個體在繁殖前的死亡'),'放大面板寫出實際世代（第 10 代的點＝第 9 代的死亡）');
 await shot(p,'die_zoom.png');await p.click('#mclose');
 await p.click('#copy');await p.waitForTimeout(200);
 const csv=await p.evaluate(()=>navigator.clipboard.readText());const lines=csv.trim().split('\n'),head=lines[0].split(',');
 const lagCols=['上一代被吃','上一代餓死','上一代溫度死亡','上一代疾病死亡','上一代被指定選汰淘汰','上一代找不到配偶次數','上一代跨區交配減少指數','上一代跨區交配減少指數NA代碼','上一代扣除距離後的跨區交配減少','上一代扣除距離後NA代碼','上一代天敵新生','上一代天敵死亡'];
 ok(lagCols.every(c=>head.includes(c))&&head.includes('代')&&head.includes('平均體色')&&head.length===45,`CSV 有 ${head.length} 個欄位，12 個差一代的欄位都以「上一代」開頭`);
 const same=await p.evaluate(text=>{const L=text.trim().split('\n'),H=L[0].split(','),keys=Object.keys(hist[0]);
  return hist.every((r,i)=>keys.every((k,j)=>{const v=L[i+1].split(',')[j];return Number.isFinite(r[k])?+v===+r[k].toFixed(3):v===''}))},csv);
 ok(same,'CSV 數值和每代記錄完全相同（只有欄位名稱改變）');
 const doc=await p.$$eval('#coldoc tr',rs=>rs.length-1);ok(doc===45,`「欄位說明」列出 ${doc} 個欄位`);

 /* 4b. V2.2.2 遺傳用語：表現型與遺傳效應值分開標示，不把連續效應值稱為等位基因頻率 */
 const gl=await p.evaluate(()=>{const T=id=>CH.find(d=>d.id===id).cv.parentElement.querySelector('.ct b').textContent,all=document.body.textContent;
  const freq=(all.match(/基因頻率/g)||[]).length,neg=(all.match(/不是傳統的等位基因頻率|不是等位基因頻率/g)||[]).length;
  const px=CH.map(d=>{const c=d.cv,a=c.getContext('2d').getImageData(0,0,c.width,c.height).data;let n=0;for(let i=3;i<a.length;i+=4)if(a[i])n++;return[d.id,n]});
  return{hist:T('hist'),cline:T('cline'),cls:T('cls'),map:T('map'),div:T('div'),gv:T('gv'),gvL:CH.find(d=>d.id==='gv').s.map(s=>s.l),divL:CH.find(d=>d.id==='div').s.map(s=>s.l),
   freq,neg,ver:document.querySelector('h1 small').textContent,coldoc:document.querySelector('#coldoc').textContent,lim:[...document.querySelectorAll('section')].find(s=>s.querySelector('h2')?.textContent==='模型限制').textContent,px}});
 ok(gl.ver==='V2.2.2','標題旁顯示版本 '+gl.ver);
 ok(gl.hist==='體色表現型分布（每代開始時）'&&gl.cline==='體色表現型 vs 位置（每代開始時）'&&gl.cls.includes('（表現型）')&&gl.map.includes('表現型平均')&&gl.div.startsWith('體色表現型變異')&&gl.divL[0]==='體色表現型標準差',
  `個體性狀的分布圖都標示為表現型：${gl.hist}、${gl.cline}、${gl.cls}、${gl.map}、${gl.div}`);
 ok(gl.gv==='遺傳效應值變異（體色的 6 個基因座）'&&gl.gvL[0]==='等位基因效應值標準差（各基因座平均）'&&gl.gvL[1]==='個體內兩份等位基因效應值的差（平均）',`基因層次的圖改名「${gl.gv}」：${gl.gvL.join('、')}`);
 ok(gl.freq===gl.neg&&gl.freq>0,`頁面上「基因頻率」出現 ${gl.freq} 次，全部是「不是…等位基因頻率」的否定說明`);
 ok(head.includes('體色表現型標準差')&&head.includes('體色等位基因效應值標準差')&&head.includes('體色個體內兩份等位基因效應值差')&&!head.includes('體色標準差')&&!head.includes('等位基因效應值標準差'),
  'CSV 欄位：體色表現型標準差、體色等位基因效應值標準差、體色個體內兩份等位基因效應值差');
 ok(gl.coldoc.includes('不是等位基因頻率')&&gl.coldoc.includes('不是雜合度')&&gl.coldoc.includes('個體體色（表現型）的標準差'),'「欄位說明」寫明哪些是表現型、哪些是遺傳效應值');
 ok(gl.lim.includes('突變只作用在子代的基因上')&&gl.lim.includes('本模型沒有設定環境對表現型的影響')&&gl.lim.includes('沒有個體因為環境需要而改變基因的機制'),'模型限制寫明遺傳機制：突變只改基因、沒有環境對表現型的影響、沒有因環境需要而改變基因');
 ok(gl.px.every(([id,n])=>n>2000),'所有圖表都有畫出內容：'+gl.px.map(([id,n])=>id+' '+n).join('、'));

 /* 5. 區域滅絕文字改成「上一代」 */
 const ext=await p.evaluate(()=>({n:regExt.filter(e=>!e.back).length,t:document.querySelector('#ext').innerText}));
 ok(ext.n>0&&ext.t.includes('上一代（第')&&ext.t.includes('上一代在')&&!ext.t.includes('這一代在'),`區域滅絕紀錄（${ext.n} 筆消失）標示上一代的死因`);
 await p.evaluate(()=>document.querySelector('#ext').scrollIntoView());await shot(p,'regional_ext.png');

 /* 6. 放大與拖動（體色地圖、體色 vs 位置、分布、平衡圖、指數圖） */
 for(const id of ['map','cline','hist','phase','spec']){await p.click(`[data-z="${id}"]`);await p.$eval('#mgen',e=>{e.value=Math.floor((+e.max)/2);e.dispatchEvent(new Event('input'))});await p.click('#mclose')}
 ok(true,'放大後拖動滑桿：體色地圖、體色 vs 位置、分布、平衡圖、指數圖都正常');

 /* 7. 天擇比較實驗（3 個種子 × 20 代）：網頁背景運算＝Node.js */
 await p.evaluate(()=>{Object.assign(P,DEF);syncUI()});
 await p.fill('#cmpN','3');await p.fill('#cmpG','20');await p.click('#cmpGo');
 await p.waitForFunction(()=>!cmpState.worker&&cmpState.res&&cmpState.res.every(r=>r.length===3),null,{timeout:300000});
 const res=await p.evaluate(()=>cmpState.res.map(rs=>rs.map(r=>({seed:r.seed,c:r.ser.c,n:r.ser.n,sel:r.ser.sel}))));
 const D=make().DEF;let eq=true;
 for(let ci=0;ci<4;ci++)for(const r of res[ci]){const o=make().runOne({...D,pred:0,dis:0,pol:0,wall:0,imm:0,mig:0,sexSel:0,warm:0,T:20,selMode:ci},r.seed,20);
  if(JSON.stringify(o.ser.c)!==JSON.stringify(r.c)||JSON.stringify(o.ser.n)!==JSON.stringify(r.n)||JSON.stringify(o.ser.sel)!==JSON.stringify(r.sel))eq=false}
 ok(eq,'天擇比較實驗：網頁背景運算的結果和 Node.js 完全相同');
 const tbl=await p.$eval('#cmpTbl',e=>e.innerText),pair=await p.$eval('#cmpPair',e=>e.innerText),cap=await p.$$eval('#cmpCharts .ccap',e=>e.map(x=>x.textContent));
 ok(tbl.includes('沒有指定選汰')&&tbl.includes('最後體色表現型標準差')&&tbl.includes('每代被指定選汰淘汰（第 1–20 代平均）')&&pair.includes('與「沒有指定選汰」比較')&&cap.some(t=>t.includes('第 g−1 代')),'比較實驗的條件名稱、表格與淘汰數圖改用新名稱並標示上一代');
 await p.evaluate(()=>document.querySelector('#cmpsec').scrollIntoView());await shot(p,'compare.png');

 /* 8. 網頁裡的模擬＝原本存下來的數據（data/compare_results.csv，沒有指定選汰，種子 1，第 1–101 代） */
 const rows=fs.readFileSync(path.join(__dirname,'../data/compare_results.csv'),'utf8').replace(/^\ufeff/,'').trim().split('\n');
 const H=rows[0].split(','),ref=rows.slice(1).map(l=>l.split(',')).filter(r=>r[0]==='沒有人為天擇'&&r[1]==='1');
 const mine=await p.evaluate(()=>{const r=runOne({...DEF,pred:0,dis:0,pol:0,wall:0,imm:0,mig:0,sexSel:0,warm:0,T:20,selMode:0},1,100);
  const K=['c','sdc','n','pL','pM','pD','e0','e1','sel','bim','bc','vr'];return r.ser.c.map((_,t)=>K.map(k=>Number.isFinite(r.ser[k][t])?String(+r.ser[k][t].toFixed(4)):''))});
 ok(ref.length===101&&mine.length===101&&ref.every((r,t)=>r.slice(3).join(',')===mine[t].join(',')),'網頁裡的模擬和 data/compare_results.csv（沒有指定選汰，種子 1，101 代）逐欄相同');

 /* 9. 手機寬度 */
 await p.setViewportSize({width:400,height:800});await p.waitForTimeout(300);
 const sw=await p.evaluate(()=>[document.documentElement.scrollWidth,document.documentElement.clientWidth]);ok(sw[0]===sw[1],`手機寬度 400 px 沒有水平捲動（${sw.join('／')}）`);
 await p.evaluate(()=>document.querySelector('#settings').scrollIntoView());await shot(p,'mobile_settings.png');

 ok(!errs.length,'沒有 JavaScript 錯誤'+(errs.length?'：'+errs.join('｜'):''));
 await b.close();console.log(fail?`共 ${fail} 項失敗`:'全部通過');process.exit(fail?1:0);
})();
