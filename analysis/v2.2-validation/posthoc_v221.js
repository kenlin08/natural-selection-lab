/* 事後補充（2026-12-18，V2.2.1 報告修訂時加入；不是事先寫定的分析，只用來核對報告與模型限制裡的文字）
   1. 實驗一 D 判準 1 的穩健性檢查：斜率的 Wilcoxon 符號等級檢定與符號檢定。
   2. 實驗一 A：平均抗病力隨世代的變化（模型限制「抗病力的代價」）。
   3. 實驗三：第 51、101 代的天敵數（報告原本引用了實驗二的天敵數，這裡改用實驗三自己的數字）。
   用法：在這個資料夾執行 node posthoc_v221.js，結果寫到 posthoc_v221.md。 */
const fs=require('fs'),path=require('path');const S=require('./stats.js');const {make}=require('./instr.js');
const out=[];const P=s=>{out.push(s);console.log(s)};
const pf=p=>p<.0001?'< 0.0001':p.toFixed(4);
const E1=JSON.parse(fs.readFileSync(path.join(__dirname,'exp1_summary.json'),'utf8'));
const slopeOf=(n,g0,g1)=>{const xs=[],ys=[];for(let g=g0;g<=g1;g++)if(Number.isFinite(n[g-1])){xs.push(g);ys.push(n[g-1])}return S.slope(xs,ys)};
P('# 事後補充分析（V2.2.1 報告修訂）\n');
P('## 1. 實驗一 D：判準 1 的穩健性檢查（種子 11–30，第 51–101 代斜率）\n');
for(const k of ['D 突變率0%（新種子）','D 突變率4%（新種子）']){const sl=E1[k].res.map(r=>slopeOf(r.n,51,101));const w=S.wilcoxonExact(sl),neg=sl.filter(v=>v<0).length,pos=sl.filter(v=>v>0).length;
 P(`- ${k}：斜率小於 0 的種子 ${neg}/20（大於 0 的 ${pos}）；Wilcoxon 符號等級 p ${pf(w.p)}；符號檢定 p ${pf(S.binomTwoSided(Math.min(neg,pos),neg+pos))}`)}
P('\n## 2. 實驗一 A：平均抗病力（種子 1–10，平均 ± 標準差）\n');
for(const k of ['A 突變率0%','A 突變率4%']){const R=E1[k].res,at=g=>R.map(r=>r.r[g-1]);
 P(`- ${k.slice(2)}：`+[1,51,101,201].map(g=>`第 ${g} 代 ${S.mean(at(g)).toFixed(3)} ± ${S.sd(at(g)).toFixed(3)}`).join('；'))}
P('\n## 3. 實驗三：天敵數（該代開始時；平均 ± 標準差，各 20 個種子）\n');
P('| 種子組 | 組別 | 第 51 代 | 第 101 代 |');P('|---|---|---|---|');
for(const [set,seeds] of [['原 201–220',Array.from({length:20},(_,i)=>201+i)],['新 321–340',Array.from({length:20},(_,i)=>321+i)]])
 for(const [grp,cfg] of [['有屏障',{bgL:15,bgR:85,wall:1,mig:.5}],['沒有屏障',{bgL:15,bgR:85}]]){const a51=[],a101=[];
  for(const s of seeds){const x=make();Object.assign(x.P,x.DEF,cfg);x.P.seed=s;x.setup();while(x.gen<=100&&!x.dead)x.step(.1);a51.push(x.hist[50].np);a101.push(x.hist[100].np)}
  P(`| ${set} | ${grp} | ${S.mean(a51).toFixed(1)} ± ${S.sd(a51).toFixed(1)} | ${S.mean(a101).toFixed(1)} ± ${S.sd(a101).toFixed(1)} |`)}
fs.writeFileSync(path.join(__dirname,'posthoc_v221.md'),out.join('\n')+'\n');
