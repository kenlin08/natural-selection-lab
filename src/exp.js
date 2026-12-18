/* 註（V2.2.1）：本腳本保留 V2.2 當時的欄位名稱，讓重跑結果能和 data/compare_results.csv 逐位元比對。
   「沒有人為天擇」＝現在的「沒有指定選汰」；「人為天擇淘汰」＝上一代被指定選汰淘汰的數量（第 g 列＝第 g−1 代）。 */
/* 四種天擇 × 10 個種子 × 100 代：與網頁「天擇比較實驗」完全相同的設定與程式（runOne） */
const fs=require('fs');const {make}=require('./lib.js');
const D=make().DEF,base={...D,pred:0,dis:0,pol:0,wall:0,imm:0,mig:0,sexSel:0,warm:0,T:20};
const C=[['沒有人為天擇',0],['方向性（偏深，強度50%）',1],['穩定性（θ=50，強度50%）',2],['分裂性（θ=50，強度50%）',3]];
const seeds=[1,2,3,4,5,6,7,8,9,10],G=100;
const avg=a=>{const v=a.filter(Number.isFinite);return v.length?v.reduce((x,y)=>x+y,0)/v.length:NaN};
const sdv=a=>{const v=a.filter(Number.isFinite);if(v.length<2)return NaN;const m=avg(v);return Math.sqrt(v.reduce((x,y)=>x+(y-m)**2,0)/(v.length-1))};
const pm=(a,d=1,s=1)=>{a=a.map(x=>x*s);return avg(a).toFixed(d)+' ± '+sdv(a).toFixed(d)};
const R=C.map(([nm,m])=>seeds.map(sd=>make().runOne({...base,selMode:m},sd,G)));
const csv=['條件,種子,代,平均體色,體色標準差,數量,淺色比例,中間型比例,深色比例,體色=0比例,體色=100比例,人為天擇淘汰,雙峰判斷,雙峰係數,谷底比'];
R.forEach((runs,ci)=>runs.forEach(r=>{for(let t=0;t<r.ser.c.length;t++)csv.push([C[ci][0],r.seed,t+1,...['c','sdc','n','pL','pM','pD','e0','e1','sel','bim','bc','vr'].map(k=>Number.isFinite(r.ser[k][t])?+r.ser[k][t].toFixed(4):'')].join(','))}));
fs.writeFileSync('compare_results.csv','\ufeff'+csv.join('\n'));
const out=[];const P=(...a)=>{const l=a.join(' ');console.log(l);out.push(l)};
P(`設定：${seeds.length} 個種子（1–10）× ${G} 次繁殖（第 1 代到第 ${G+1} 代）；起始 ${base.n} 隻、平均體色 ${base.c}、標準差 ${base.cv}；突變率 ${base.mutR}%、幅度 ×${base.mutS}；K=${base.K}；有性生殖；無天敵、疾病、污染、屏障、遷入、性擇、溫度變化`);
P('\n【第 101 代結果：各種子平均 ± 標準差】');
P('條件 | 滅絕 | 平均體色 | 體色標準差 | 數量 | 淺% | 中% | 深% | 到0% | 到100% | 雙峰/不確定/沒有/NA | 每代天擇淘汰');
R.forEach((runs,ci)=>{const f=k=>runs.filter(r=>!r.ext).map(r=>r.ser[k][G]);const b=f('bim');
 P(`${C[ci][0]} | ${runs.filter(r=>r.ext).length} | ${pm(f('c'))} | ${pm(f('sdc'))} | ${pm(f('n'),0)} | ${pm(f('pL'),0,100)} | ${pm(f('pM'),0,100)} | ${pm(f('pD'),0,100)} | ${pm(f('e0'),0,100)} | ${pm(f('e1'),0,100)} | ${b.filter(x=>x===1).length}/${b.filter(x=>x===.5).length}/${b.filter(x=>x===0).length}/${b.filter(x=>!Number.isFinite(x)).length} | ${pm(runs.map(r=>avg(r.ser.sel.slice(1))))}`)});
P('\n【隨時間變化（各種子平均 ± 標準差）】');
for(const k of [['c','平均體色'],['sdc','體色標準差'],['pM','中間型比例(%)']]){P(k[1]+'：');
 R.forEach((runs,ci)=>P('  '+C[ci][0]+'： '+[1,26,51,76,101].map(g=>'第'+g+'代 '+pm(runs.map(r=>r.ser[k[0]][g-1]),1,k[0]==='pM'?100:1)).join('｜')))}
P('\n【與「沒有人為天擇」的配對差（同一種子相減，第 101 代）】');
for(let ci=1;ci<4;ci++){const d=k=>seeds.map((s,i)=>R[ci][i].ser[k][G]-R[0][i].ser[k][G]);
 P(`${C[ci][0]}：平均體色 ${pm(d('c'))}｜標準差 ${pm(d('sdc'))}｜中間型 ${pm(d('pM'),1,100)} 個百分點｜深色 ${pm(d('pD'),1,100)} 個百分點｜${['c','sdc','pM'].map(k=>k+' 同方向的種子數 '+d(k).filter(x=>Math.sign(x)===Math.sign(avg(d(k)))).length+'/10').join('，')}`)}
P('\n【沒有人為天擇與分裂性天擇：各種子最後的體色分布】');
const BT=s=>s.bim===1?'雙峰':s.bim===.5?'不確定':s.bim===0?'沒有明顯雙峰':'NA';
for(const ci of [0,3])R[ci].forEach(r=>{const s=r.fs;P(`${C[ci][0]} 種子 ${r.seed}：平均 ${s.m.toFixed(1)}、標準差 ${s.sd.toFixed(1)}、淺/中/深 ${Math.round(s.pL*100)}/${Math.round(s.pM*100)}/${Math.round(s.pD*100)}%、到 0/100：${Math.round(s.e0*100)}/${Math.round(s.e1*100)}%、谷底比 ${Number.isFinite(s.vr)?s.vr.toFixed(2):'NA'}、BC ${Number.isFinite(s.bc)?s.bc.toFixed(3):'NA'} → ${BT(s)}｜直方圖(每格5) ${r.fh.join(' ')}`)});
P('\n【方向性天擇：各種子最後的體色分布】');
R[1].forEach(r=>{const s=r.fs;P(`種子 ${r.seed}：平均 ${s.m.toFixed(1)}、標準差 ${s.sd.toFixed(1)}、到 100：${Math.round(s.e1*100)}%、谷底比 ${Number.isFinite(s.vr)?s.vr.toFixed(2):'NA'}、BC ${Number.isFinite(s.bc)?s.bc.toFixed(3):'NA'} → ${BT(s)}`)});
fs.writeFileSync('exp_out.txt',out.join('\n'));
