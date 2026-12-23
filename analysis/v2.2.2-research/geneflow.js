/* 實驗五的補充量測：跨區基因流（計畫寫定之後才加入，不是事先規定的指標）。
   原因：無屏障組沒有「遷徙率」機制，個體是自己走過中線，所以「遷徙次數」兩組無法直接比較。
   做法：用和 run.js 完全相同的設定與種子重跑，只多記錄（不呼叫隨機數、不改任何狀態）：
   - moved：活到繁殖、而且繁殖時所在區域和出生區域不同的個體數（有屏障時應為 0）。
   - mo2、fa2：子代中，母親（父親）出生在「子代出生區的另一側」的隻數。子代出生區＝遷徙之後的位置。
   - 跨區基因流比例 m＝(mo2+fa2) ÷ (2 × 子代數)：子代的基因有多少比例來自出生在另一側的親代。
   執行時逐一比對每代記錄和 raw/exp5.json 是否相同。用法：node geneflow.js 有屏障|無屏障 */
const fs=require('fs'),path=require('path');
const ORIG=fs.readFileSync(path.join(__dirname,'../../src/sim.js'),'utf8');
let s=ORIG;const rep=(a,b)=>{if(s.split(a).length!==2)throw new Error('patch point not unique: '+a);s=s.replace(a,()=>b)};
rep('place(kid,mo);kids.push(kid);','place(kid,mo);kids.push(kid);__R.par.push(mo.hx<MIDX?0:1,fa.hx<MIDX?0:1);');
rep('  surv.push(b);','  surv.push(b);if((b.x<MIDX)!==(b.hx<MIDX))__R.moved++;');
const make=new Function('__R',s+';return{P,DEF,MIDX,setup,step,get gen(){return gen},get dead(){return dead},get hist(){return hist},get bugs(){return bugs}}');
const J=JSON.parse(fs.readFileSync(path.join(__dirname,'raw/exp5.json'),'utf8')),gname=process.argv[2],g=J.groups.find(q=>q.name===gname);
const LAG=['sel','nomate','RI','rin','RIs','risn','pred','starve','heat','sick','pborn','pdied'];
const out=[];let diff=0;
for(const old of g.runs){
 const R={par:[],moved:0},x=make(R);Object.assign(x.P,x.DEF,g.cfg);x.P.seed=old.seed;x.setup();
 while(!x.dead&&x.gen-1<J.G){
  const t=x.gen-1;if(t>=J.removeWallAt&&x.P.wall)x.P.wall=0;x.step(.1);
  if(x.gen-1!==t){const kids=x.bugs;let mo2=0,fa2=0;
   if(R.par.length!==2*kids.length)throw new Error('子代數不符');
   kids.forEach((k,i)=>{const sd=k.hx<x.MIDX?0:1;if(R.par[2*i]!==sd)mo2++;if(R.par[2*i+1]!==sd)fa2++});
   out.push({group:gname,seed:old.seed,t,moved:R.moved,kids:kids.length,mo2,fa2,m:kids.length?(mo2+fa2)/(2*kids.length):null});R.par=[];R.moved=0}
 }
 const H=JSON.parse(JSON.stringify(x.hist));
 for(let t=0;t<H.length;t++)for(const k in H[t]){const a=H[t][k],b=LAG.includes(k)?(t>0?old.rows[t-1][k]:undefined):old.rows[t][k];if(b!==undefined&&a!==b)diff++}
}
fs.writeFileSync(path.join(__dirname,'raw',`exp5_geneflow_${gname==='有屏障'?'wall':'nowall'}.json`),JSON.stringify(out));
console.log(`${gname}：${g.runs.length} 個種子，${out.length} 列；和 raw/exp5.json 每代記錄不同的欄位數：${diff}`);process.exit(diff?1:0);
