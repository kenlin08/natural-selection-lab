/* 讀取實驗輸出，計算平均、標準差、配對差、95% 信賴區間與檢定，輸出 results.md（報告用表格）與 per_seed 表 */
const fs=require('fs');const S=require('./stats.js');
const out=[];const P=(...a)=>out.push(a.join(''));
const f1=v=>Number.isFinite(v)?v.toFixed(1):'NA',f2=v=>Number.isFinite(v)?v.toFixed(2):'NA',f3=v=>Number.isFinite(v)?v.toFixed(3):'NA';
const pf=p=>!Number.isFinite(p)?'NA':p<.0001?'< 0.0001':p.toFixed(4);
const ms=(a,d=1)=>{const v=a.filter(Number.isFinite);if(!v.length)return'NA';const m=S.mean(v);return(d===0?m.toFixed(0):m.toFixed(d))+(v.length>1?' ± '+S.sd(v).toFixed(d):'')+(v.length<a.length?`（n=${v.length}）`:'')};
const pr=(r,d=1)=>`${r.diff>=0?'+':''}${r.diff.toFixed(d)}（${r.ci[0].toFixed(d)} 到 ${r.ci[1].toFixed(d)}）`;
const tests=r=>`t(${r.df})＝${r.t.toFixed(2)}，p ${pf(r.p)}；Wilcoxon p ${pf(r.wilcoxon.p)}；方向 ${r.sign.pos} 正 ${r.sign.neg} 負（符號檢定 p ${pf(r.sign.p)}）；dz＝${r.dz.toFixed(2)}`;
/* ---------- 實驗一 ---------- */
const E1=JSON.parse(fs.readFileSync('exp1_summary.json','utf8'));
const at=(arr,g)=>arr[g-1];/* 第 g 代普查 */
const brAt=(res,g)=>res.br[g];/* 第 g 代的出生與死亡（存在 hist[g]） */
const slopeOf=(n,g0,g1)=>{const xs=[],ys=[];for(let g=g0;g<=g1;g++)if(Number.isFinite(n[g-1])){xs.push(g);ys.push(n[g-1])}return S.slope(xs,ys)};
P('## 實驗一：沒有天敵時族群為什麼下降\n');
P('### A. 突變率 0／1／2／4%（種子 1–10，200 次繁殖）\n');
P('| 突變率 | 第 2 代 | 第 51 代 | 第 101 代 | 第 201 代 | 第 51–101 代斜率（95% CI；p） | 第 101–201 代斜率（95% CI） | 第 101 代平均速度 | 第 201 代平均速度 | 第 101 代每隻需求 |');
P('|---|---|---|---|---|---|---|---|---|---|');
const A=['A 突變率0%','A 突變率1%','A 突變率2%','A 突變率4%'];
for(const k of A){const R=E1[k].res;const sl=S.oneSample(R.map(r=>slopeOf(r.n,51,101))),sl2=S.oneSample(R.map(r=>slopeOf(r.n,101,201)));
 P(`| ${k.slice(5)} | ${ms(R.map(r=>at(r.n,2)),0)} | ${ms(R.map(r=>at(r.n,51)),0)} | ${ms(R.map(r=>at(r.n,101)),0)} | ${ms(R.map(r=>at(r.n,201)),0)} | ${sl.mean.toFixed(2)}（${sl.ci[0].toFixed(2)} 到 ${sl.ci[1].toFixed(2)}；p ${pf(sl.p)}） | ${sl2.mean.toFixed(2)}（${sl2.ci[0].toFixed(2)} 到 ${sl2.ci[1].toFixed(2)}） | ${ms(R.map(r=>at(r.v,101)),2)} | ${ms(R.map(r=>at(r.v,201)),2)} | ${ms(R.map(r=>at(r.needC,101)),2)} |`)}
P('\n與突變率 0 的配對比較（第 101 代數量，同一種子相減）：\n');
for(const k of A.slice(1)){const x=E1[k].res.map(r=>at(r.n,101)),y=E1[A[0]].res.map(r=>at(r.n,101)),r=S.paired(x,y);P(`- ${k.slice(5)} − 0%：${pr(r,1)} 隻；${tests(r)}`)}
P('\n每代的出生與死亡（第 100 代，也就是第 100 代個體在繁殖前的死亡，平均 ± 標準差）：\n');
P('| 突變率 | 普查數量 | 被吃 | 餓死 | 溫度 | 疾病 | 存活到繁殖 | 出生數 | 每個存活者的子代 | 子代目標數／上限 | 找不到配偶 | 食物份數 | 剩下沒吃的食物 | 活著的個體總需求 |');
P('|---|---|---|---|---|---|---|---|---|---|---|---|---|---|');
for(const k of A){const R=E1[k].res,b=R.map(r=>brAt(r,100));
 P(`| ${k.slice(5)} | ${ms(b.map(x=>x.n0),0)} | ${ms(b.map(x=>x.dc.pred),1)} | ${ms(b.map(x=>x.dc.starve),0)} | ${ms(b.map(x=>x.dc.heat),1)} | ${ms(b.map(x=>x.dc.sick),1)} | ${ms(b.map(x=>x.surv),0)} | ${ms(b.map(x=>x.births),0)} | ${ms(b.map(x=>x.births/x.surv),2)} | ${ms(b.map(x=>x.N),0)}／${b[0].cap} | ${ms(b.map(x=>x.noMate),1)} | ${b[0].food} | ${ms(b.map(x=>x.left),1)} | ${ms(b.map(x=>x.need*x.nAlive),0)} |`)}
{const mx=Math.max(...A.flatMap(k=>E1[k].res.flatMap(r=>r.br.filter(Boolean).map(b=>b.N)))),nm=A.flatMap(k=>E1[k].res.flatMap(r=>r.br.filter(Boolean).map(b=>b.noMate))).reduce((a,b)=>a+b,0);
 const capHit=A.flatMap(k=>E1[k].res.flatMap(r=>r.br.filter(Boolean).filter(b=>b.N>=b.cap))).length;
 P(`\n- 四種突變率、全部 200 代中，子代目標數最大 ${mx}（上限 450），碰到上限的代數 ${capHit}；找不到配偶的總次數 ${nm}。`);}
/* 死亡比例隨時間 */
P('\n死亡原因占當代普查數量的比例（突變率 4%，種子 1–10 平均）：\n');
P('| 世代 | 餓死 | 溫度 | 存活到繁殖 | 平均速度（標準差） | 平均體型（標準差） | 每隻需求 | 平均吃到（活著的個體） |');P('|---|---|---|---|---|---|---|---|');
for(const g of [1,2,11,26,51,76,101,151,200]){const R=E1['A 突變率4%'].res,b=R.map(r=>brAt(r,g));
 P(`| ${g} | ${ms(b.map(x=>x.dc.starve/x.n0*100),1)}% | ${ms(b.map(x=>x.dc.heat/x.n0*100),1)}% | ${ms(b.map(x=>x.surv/x.n0*100),1)}% | ${f2(S.mean(R.map(r=>at(r.v,g))))}（${f2(S.mean(R.map(r=>at(r.sdv,g))))}） | ${f2(S.mean(R.map(r=>at(r.z,g))))}（${f2(S.mean(R.map(r=>at(r.sdz,g))))}） | ${f2(S.mean(R.map(r=>at(r.needC,g))))} | ${f2(S.mean(b.map(x=>x.eat)))} |`)}
/* 數量 × 需求 */
{const pts=[];for(const k of Object.keys(E1))for(const r of E1[k].res)for(const g of [51,101])if(Number.isFinite(at(r.n,g))&&Number.isFinite(at(r.needC,g)))pts.push([at(r.n,g),at(r.needC,g)]);
 const prod=pts.map(([n,d])=>n*d);const lx=pts.map(p=>Math.log(p[1])),ly=pts.map(p=>Math.log(p[0]));const b=S.slope(lx,ly);
 const mx=S.mean(lx),my=S.mean(ly);let sxy=0,sxx=0,syy=0;lx.forEach((x,i)=>{sxy+=(x-mx)*(ly[i]-my);sxx+=(x-mx)**2;syy+=(ly[i]-my)**2});
 P(`\n- 所有條件、所有種子的第 51 與第 101 代（${pts.length} 個點）：族群數量 × 每隻平均需求＝${ms(prod,0)}（食物每代 435 份）。log(數量) 對 log(每隻需求) 的斜率＝${b.toFixed(2)}，相關係數 r＝${(sxy/Math.sqrt(sxx*syy)).toFixed(3)}。斜率接近 −1 表示「數量和每隻需求成反比」。`);}
P('\n### B. 逐一關閉單一性狀的突變（突變率 4%，種子 1–10，第 101 代）\n');
P('| 條件 | 第 101 代數量 | 和「全部突變」相比（95% CI） | 檢定 | 第 101 代平均速度 | 速度標準差 | 體型標準差 |');P('|---|---|---|---|---|---|---|');
{const base=E1['A 突變率4%'].res;P(`| 全部突變（A 的 4%） | ${ms(base.map(r=>at(r.n,101)),0)} | — | — | ${ms(base.map(r=>at(r.v,101)),2)} | ${ms(base.map(r=>at(r.sdv,101)),3)} | ${ms(base.map(r=>at(r.sdz,101)),3)} |`);
 for(const k of Object.keys(E1).filter(k=>k.startsWith('B '))){const R=E1[k].res,r=S.paired(R.map(x=>at(x.n,101)),base.map(x=>at(x.n,101)));
  P(`| ${k.slice(2)} | ${ms(R.map(x=>at(x.n,101)),0)} | ${pr(r,1)} | p ${pf(r.p)}；Wilcoxon p ${pf(r.wilcoxon.p)}；${r.sign.pos} 正 ${r.sign.neg} 負 | ${ms(R.map(x=>at(x.v,101)),2)} | ${ms(R.map(x=>at(x.sdv,101)),3)} | ${ms(R.map(x=>at(x.sdz,101)),3)} |`)}}
P('\n### C. 速度與體型沒有起始差異（突變率 4%，種子 1–10，第 101 代）\n');
P('| 條件 | 第 101 代數量 | 平均速度 | 平均體型 | 每隻需求 |');P('|---|---|---|---|---|');
const C=['C 速度體型都不能變','C 只有體型能變','C 只有速度能變'];
for(const k of C){const R=E1[k].res;P(`| ${k.slice(2)} | ${ms(R.map(x=>at(x.n,101)),0)} | ${ms(R.map(x=>at(x.v,101)),2)} | ${ms(R.map(x=>at(x.z,101)),2)} | ${ms(R.map(x=>at(x.needC,101)),2)} |`)}
for(const k of C.slice(1)){const r=S.paired(E1[k].res.map(x=>at(x.n,101)),E1[C[0]].res.map(x=>at(x.n,101)));P(`- ${k.slice(2)} − 都不能變：${pr(r,1)} 隻；${tests(r)}`)}
P('\n### D. 新種子重驗（種子 11–30，事先寫定的判準）\n');
{const d0=E1['D 突變率0%（新種子）'].res,d4=E1['D 突變率4%（新種子）'].res,fx=E1['D 速度體型都不能變（新種子）'].res,ov=E1['D 只有速度能變（新種子）'].res;
 const s0=S.oneSample(d0.map(r=>slopeOf(r.n,51,101))),s4=S.oneSample(d4.map(r=>slopeOf(r.n,51,101)));
 P(`- 判準 1（突變率 0 時第 51–101 代斜率的 95% CI 小於 0）：斜率 ${s0.mean.toFixed(2)}（${s0.ci[0].toFixed(2)} 到 ${s0.ci[1].toFixed(2)}），p ${pf(s0.p)} → ${s0.ci[1]<0?'符合':'不符合'}。突變率 4% 為 ${s4.mean.toFixed(2)}（${s4.ci[0].toFixed(2)} 到 ${s4.ci[1].toFixed(2)}）。`);
 const r=S.paired(ov.map(x=>at(x.n,101)),fx.map(x=>at(x.n,101)));
 P(`- 判準 2（只有速度能變的第 101 代數量顯著低於都不能變）：${ms(ov.map(x=>at(x.n,101)),0)} 對 ${ms(fx.map(x=>at(x.n,101)),0)}，配對差 ${pr(r,1)}；${tests(r)} → ${r.p<.05&&r.diff<0?'符合':'不符合'}。`);
 const r2=S.paired(d4.map(x=>at(x.n,101)),d0.map(x=>at(x.n,101)));
 P(`- 補充：突變率 4% 對 0%，第 101 代 ${ms(d4.map(x=>at(x.n,101)),0)} 對 ${ms(d0.map(x=>at(x.n,101)),0)}，配對差 ${pr(r2,1)}；${tests(r2)}。第 101 代平均速度 ${ms(d4.map(x=>at(x.v,101)),2)} 對 ${ms(d0.map(x=>at(x.v,101)),2)}；只有速度能變 ${ms(ov.map(x=>at(x.v,101)),2)}。`);}
/* 每個種子 */
const seedTab=['\n#### 每個種子的第 101 代數量（實驗一）\n','| 種子 | '+Object.keys(E1).filter(k=>!k.startsWith('D')).map(k=>k.replace(/^[ABC] /,'')).join(' | ')+' |','|---|'+Object.keys(E1).filter(k=>!k.startsWith('D')).map(()=>'---').join('|')+'|'];
for(let i=0;i<10;i++)seedTab.push(`| ${i+1} | `+Object.keys(E1).filter(k=>!k.startsWith('D')).map(k=>at(E1[k].res[i].n,101)).join(' | ')+' |');
seedTab.push('\n| 種子 | 突變率0% | 突變率4% | 速度體型都不能變 | 只有速度能變 |','|---|---|---|---|---|');
for(let i=0;i<20;i++)seedTab.push(`| ${11+i} | `+['D 突變率0%（新種子）','D 突變率4%（新種子）','D 速度體型都不能變（新種子）','D 只有速度能變（新種子）'].map(k=>at(E1[k].res[i].n,101)).join(' | ')+' |');
/* ---------- 實驗二 ---------- */
const E2=JSON.parse(fs.readFileSync('exp2_summary.json','utf8'));
P('\n## 實驗二：天敵與保護色（配對）\n');
const seed2=[];
for(const set of Object.keys(E2)){const A1=E2[set]['有天敵'],B1=E2[set]['沒有天敵'];
 const r=S.paired(A1.map(x=>x.absd),B1.map(x=>x.absd)),rm=S.paired(A1.map(x=>x.mm),B1.map(x=>x.mm)),rs=S.paired(A1.map(x=>x.sdc),B1.map(x=>x.sdc)),rn=S.paired(A1.map(x=>x.n),B1.map(x=>x.n));
 P(`### ${set}（${A1.length} 對）\n`);
 P('| 指標（第 101 代） | 有天敵 | 沒有天敵 | 配對差（有−沒有，95% CI） | 檢定 |');P('|---|---|---|---|---|');
 P(`| **主要：平均體色與背景的絕對差** | ${ms(A1.map(x=>x.absd),1)} | ${ms(B1.map(x=>x.absd),1)} | ${pr(r,1)} | ${tests(r)} |`);
 P(`| 平均保護色差異 | ${ms(A1.map(x=>x.mm),1)} | ${ms(B1.map(x=>x.mm),1)} | ${pr(rm,1)} | ${tests(rm)} |`);
 P(`| 體色標準差 | ${ms(A1.map(x=>x.sdc),1)} | ${ms(B1.map(x=>x.sdc),1)} | ${pr(rs,1)} | p ${pf(rs.p)} |`);
 P(`| 族群數量 | ${ms(A1.map(x=>x.n),0)} | ${ms(B1.map(x=>x.n),0)} | ${pr(rn,0)} | p ${pf(rn.p)} |`);
 P(`| 平均體色 | ${ms(A1.map(x=>x.c),1)} | ${ms(B1.map(x=>x.c),1)} | — | — |`);
 const pd=A1.map(x=>S.mean(x.predDeaths.filter(Number.isFinite)));P(`\n- 有天敵組：每代天敵造成的死亡（第 1–100 代平均）${ms(pd,1)} 隻；第 101 代天敵數 ${ms(A1.map(x=>x.np),1)}。`);
 P('- 平均體色與背景的絕對差隨時間（平均 ± 標準差）：');
 for(const g of [1,11,26,51,76,101])P(`  - 第 ${g} 代：有天敵 ${ms(A1.map(x=>x.absTraj[g-1]),1)}；沒有天敵 ${ms(B1.map(x=>x.absTraj[g-1]),1)}`);
 seed2.push(`\n#### ${set}：每個種子（第 101 代）\n`,'| 種子 | 有天敵 |c̄−25| | 沒有天敵 |c̄−25| | 差 | 有天敵 平均體色 | 沒有天敵 平均體色 | 有天敵 保護色差異 | 沒有天敵 保護色差異 | 有天敵 數量 | 沒有天敵 數量 |','|---|---|---|---|---|---|---|---|---|---|');
 A1.forEach((x,i)=>{const y=B1[i];seed2.push(`| ${x.seed} | ${f1(x.absd)} | ${f1(y.absd)} | ${f1(x.absd-y.absd)} | ${f1(x.c)} | ${f1(y.c)} | ${f1(x.mm)} | ${f1(y.mm)} | ${x.n} | ${y.n} |`)})}
{const all=k=>Object.keys(E2).flatMap(s=>E2[s][k]);const r=S.paired(all('有天敵').map(x=>x.absd),all('沒有天敵').map(x=>x.absd));P(`\n- 補充（兩組種子合併 ${r.n} 對）：主要指標配對差 ${pr(r,1)}；${tests(r)}`)}
/* ---------- 實驗三 ---------- */
const E3=JSON.parse(fs.readFileSync('exp3_summary.json','utf8'));
P('\n## 實驗三：地理隔離（配對）\n');
const seed3=[];
const avgOver=(rec,g0,g1,k)=>{const v=rec.filter(r=>r.gen>=g0&&r.gen<=g1).map(r=>r[k]).filter(Number.isFinite);return v.length?S.mean(v):NaN};
for(const set of Object.keys(E3)){const W=E3[set]['有屏障'],N=E3[set]['沒有屏障'];
 const ok=W.map((w,i)=>Number.isFinite(w.g101.avg)&&Number.isFinite(N[i].g101.avg));const Wp=W.filter((_,i)=>ok[i]),Np=N.filter((_,i)=>ok[i]);
 const r=S.paired(Wp.map(x=>x.g101.avg),Np.map(x=>x.g101.avg));
 P(`### ${set}（${W.length} 對；兩組兩區都有蟲、可計算主要指標的 ${Wp.length} 對）\n`);
 P('| 指標（第 101 代） | 有屏障 | 沒有屏障 | 配對差（有−沒有，95% CI） | 檢定 |');P('|---|---|---|---|---|');
 P(`| **主要：兩區與各自背景的平均差距** | ${ms(Wp.map(x=>x.g101.avg),1)} | ${ms(Np.map(x=>x.g101.avg),1)} | ${pr(r,1)} | ${tests(r)} |`);
 for(const [k,lab] of [['cL','左區平均體色（背景 15）'],['cR','右區平均體色（背景 85）'],['dl','左區差距'],['dr','右區差距'],['Q','左右區域體色差異 η²'],['n','族群數量'],['nL','左區數量'],['nR','右區數量']]){
  const a=W.map(x=>x.g101[k]),b=N.map(x=>x.g101[k]);const okk=a.map((v,i)=>Number.isFinite(v)&&Number.isFinite(b[i]));const rr=S.paired(a.filter((_,i)=>okk[i]),b.filter((_,i)=>okk[i]));
  P(`| ${lab} | ${ms(a,k==='Q'?3:k.startsWith('n')?0:1)} | ${ms(b,k==='Q'?3:k.startsWith('n')?0:1)} | ${pr(rr,k==='Q'?3:1)} | p ${pf(rr.p)} |`)}
 const mW=W.map(x=>x.g101.dl<25&&x.g101.dr<25?1:0),mN=N.map(x=>x.g101.dl<25&&x.g101.dr<25?1:0),mc=S.mcnemar(mW,mN);
 P(`\n- 兩邊都維持保護色（兩區差距都 < 25；某區沒有蟲算沒有維持）：有屏障 ${mW.reduce((a,b)=>a+b,0)}/${W.length}，沒有屏障 ${mN.reduce((a,b)=>a+b,0)}/${N.length}；只有有屏障維持 ${mc.only1} 對、只有沒有屏障維持 ${mc.only2} 對，McNemar 精確 p ${pf(mc.p)}。`);
 const emp=W.filter((x,i)=>!ok[i]).map(x=>x.seed),empN=N.filter((x,i)=>!ok[i]).map(x=>x.seed);if(emp.length||empN.length)P(`- 第 101 代某一區沒有蟲的種子：有屏障 ${emp.join('、')||'無'}；沒有屏障 ${empN.join('、')||'無'}。`);
 /* 交配 */
 P('\n交配（每代成功交配的配對；第 91–100 代平均）：\n');
 P('| 組別 | 跨區配對比例 O | 隨機交配預期 E | 跨區交配減少指數 RI | 依距離預期 Es | 扣除距離後 RIs |');P('|---|---|---|---|---|---|');
 P(`| 沒有屏障 | ${ms(N.map(x=>avgOver(x.rec,91,100,'O')),4)} | ${ms(N.map(x=>avgOver(x.rec,91,100,'E')),3)} | ${ms(N.map(x=>avgOver(x.rec,91,100,'RI')),3)} | ${ms(N.map(x=>avgOver(x.rec,91,100,'Es')),4)} | ${ms(N.map(x=>avgOver(x.rec,91,100,'RIs')),3)} |`);
 P(`| 有屏障 | 0（屏障禁止） | — | NA（屏障開啟） | — | NA |`);
 P('\n二次接觸（探索性）：第 101 代之後兩組都沒有屏障，第 101–110 代繁殖的平均：\n');
 P('| 原本的組別 | 跨區配對比例 O | 隨機交配預期 E | RI | 依距離預期 Es | RIs | 第 111 代 η² |');P('|---|---|---|---|---|---|---|');
 for(const [lab,G] of [['原本有屏障',W],['原本沒有屏障',N]])P(`| ${lab} | ${ms(G.map(x=>avgOver(x.rec,101,110,'O')),4)} | ${ms(G.map(x=>avgOver(x.rec,101,110,'E')),3)} | ${ms(G.map(x=>avgOver(x.rec,101,110,'RI')),3)} | ${ms(G.map(x=>avgOver(x.rec,101,110,'Es')),4)} | ${ms(G.map(x=>avgOver(x.rec,101,110,'RIs')),3)} | ${ms(G.map(x=>{const r=x.rec.find(q=>q.gen===111);return r?r.Q:NaN}),3)} |`);
 {const a=W.map(x=>avgOver(x.rec,101,110,'RIs')),b=N.map(x=>avgOver(x.rec,101,110,'RIs'));const okk=a.map((v,i)=>Number.isFinite(v)&&Number.isFinite(b[i]));
  if(okk.filter(Boolean).length>=3){const rr=S.paired(a.filter((_,i)=>okk[i]),b.filter((_,i)=>okk[i]));P(`\n- 二次接觸後「扣除距離後的跨區交配減少」，原本有屏障 − 原本沒有屏障：${pr(rr,3)}；p ${pf(rr.p)}（${rr.n} 對）。`)}
  const oneSampleW=S.oneSample(a.filter(Number.isFinite));P(`- 原本有屏障的組，二次接觸後 RIs 與 0 比較：平均 ${oneSampleW.mean.toFixed(3)}（${oneSampleW.ci[0].toFixed(3)} 到 ${oneSampleW.ci[1].toFixed(3)}），p ${pf(oneSampleW.p)}。`)}
 seed3.push(`\n#### ${set}：每個種子（第 101 代）\n`,'| 種子 | 有屏障 左/右平均體色 | 有屏障 平均差距 | 沒有屏障 左/右平均體色 | 沒有屏障 平均差距 | 差 | 有屏障 η² | 沒有屏障 η² | 沒有屏障 第91–100代 RI / RIs | 有屏障 二次接觸 RIs |','|---|---|---|---|---|---|---|---|---|---|');
 W.forEach((w,i)=>{const n=N[i],a=w.g101,b=n.g101;seed3.push(`| ${w.seed} | ${f1(a.cL)} / ${f1(a.cR)} | ${f1(a.avg)} | ${f1(b.cL)} / ${f1(b.cR)} | ${f1(b.avg)} | ${f1(a.avg-b.avg)} | ${f3(a.Q)} | ${f3(b.Q)} | ${f3(avgOver(n.rec,91,100,'RI'))} / ${f3(avgOver(n.rec,91,100,'RIs'))} | ${f3(avgOver(w.rec,101,110,'RIs'))} |`)})}
{const all=k=>Object.keys(E3).flatMap(s=>E3[s][k]);const W=all('有屏障'),N=all('沒有屏障');const ok=W.map((w,i)=>Number.isFinite(w.g101.avg)&&Number.isFinite(N[i].g101.avg));
 const r=S.paired(W.filter((_,i)=>ok[i]).map(x=>x.g101.avg),N.filter((_,i)=>ok[i]).map(x=>x.g101.avg));P(`\n- 補充（兩組種子合併 ${r.n} 對）：主要指標配對差 ${pr(r,1)}；${tests(r)}`)}
fs.writeFileSync('results.md',out.join('\n'));fs.writeFileSync('per_seed.md',['# 每個種子的原始結果（第 101 代）',...seedTab,...seed2,...seed3].join('\n'));
console.log(out.join('\n'));
