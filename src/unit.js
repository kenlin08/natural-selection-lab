const {make,run}=require('./lib.js');
let fails=0;const ok=(c,m)=>{console.log((c?'通過':'失敗')+'  '+m);if(!c)fails++};
const A=make();
// 1. 選汰函數
A.P.selMode=1;A.P.selDir=1;
for(const S of [0,30,60,100]){A.P.selStr=S;const v=[0,25,50,75,100].map(c=>A.selFit(c));
 ok(v.every((x,i)=>i==0||x>=v[i-1]-1e-12),`方向性偏深 S=${S}%：存活率隨體色單調不減 ${v.map(x=>x.toFixed(2)).join(' ')}`)}
A.P.selDir=-1;A.P.selStr=60;{const v=[0,25,50,75,100].map(c=>A.selFit(c));ok(v.every((x,i)=>i==0||x<=v[i-1]+1e-12),`方向性偏淺：存活率隨體色單調不增 ${v.map(x=>x.toFixed(2)).join(' ')}`)}
A.P.selDir=1;A.P.selOpt=50;{A.P.selStr=60;const a=A.selFit(50),b=A.selFit(100),c=A.selFit(0);ok(b>a&&a>c,`方向性與 selOpt 無關（selOpt=50 時 c=0/50/100 → ${c.toFixed(2)}/${a.toFixed(2)}/${b.toFixed(2)}）`)}
{const gap=S=>{A.P.selStr=S;return A.selFit(100)-A.selFit(0)};ok(gap(0)===0&&gap(30)<gap(60)&&gap(60)<gap(100),`方向性：強度越大，最有利與最不利的差距越大（0/30/60/100%：${[0,30,60,100].map(gap).map(x=>x.toFixed(2)).join('/')}）`)}
for(const m of [1,2,3]){A.P.selMode=m;A.P.selStr=0;ok([0,20,50,80,100].every(c=>A.selFit(c)===1),`模式 ${m}，強度 0：沒有額外淘汰`)}
A.P.selMode=2;A.P.selStr=60;A.P.selOpt=50;{const v=[0,30,50,70,100].map(c=>A.selFit(c));ok(v[2]===1&&v[1]<1&&v[0]<v[1]&&Math.abs(v[1]-v[3])<1e-12,`穩定性：θ 處最高、兩側對稱遞減 ${v.map(x=>x.toFixed(2)).join(' ')}`)}
A.P.selMode=3;{const v=[0,30,50,70,100].map(c=>A.selFit(c));ok(Math.abs(v[2]-.4)<1e-12&&v[1]>v[2]&&v[0]>v[1]&&Math.abs(v[1]-v[3])<1e-12,`分裂性：θ 處最低、往兩端遞增 ${v.map(x=>x.toFixed(2)).join(' ')}`)}
// 2. 突變率與突變幅度互相獨立
function mutStats(rate,size){const B=make();B.setSeed(9);const n=B.NT*2*B.L;let changed=0,tot=0,ss=0,cc=0;
 for(let k=0;k<4000;k++){const g=new Float32Array(n);B.mutate(g,rate,size);for(let i=0;i<n;i++){tot++;if(g[i]!==0){changed++;if(i<2*B.L){ss+=g[i]*g[i];cc++}}}}
 return{freq:changed/tot,sdC:cc?Math.sqrt(ss/cc):NaN}}
const m1=mutStats(.04,1),m2=mutStats(.04,2.5),m3=mutStats(.12,1);
ok(Math.abs(m1.freq-.04)<.003&&Math.abs(m2.freq-.04)<.003,`改突變幅度不改變突變發生頻率：幅度1→${m1.freq.toFixed(4)}，幅度2.5→${m2.freq.toFixed(4)}（設定 0.04）`);
ok(Math.abs(m1.sdC-5)<.4&&Math.abs(m3.sdC-5)<.4,`改突變率不改變單次突變幅度：體色等位基因每次改變的標準差 率4%→${m1.sdC.toFixed(2)}，率12%→${m3.sdC.toFixed(2)}（設定 5）`);
ok(Math.abs(m2.sdC-12.5)<1,`突變幅度倍數 2.5 → 體色每次改變的標準差 ${m2.sdC.toFixed(2)}（預期 12.5）`);
ok(Math.abs(m3.freq-.12)<.005,`突變率 12% → 實際發生頻率 ${m3.freq.toFixed(4)}`);
{const z=mutStats(0,1);ok(z.freq===0,'突變率 0：沒有任何等位基因改變')}
// 3. 擇偶挑剔度由基因決定、起始 0 時不會被往上推
{const h=run(make(),{pred:0},3,101);ok(h.at(-1).k<1,`起始挑剔度 0、無天敵、100 代後平均挑剔度 ${h.at(-1).k.toFixed(2)}（舊版約 2～3）`)}
// 4. 配偶用二維距離
function mateTest(mx,my,wall){const B=make();Object.assign(B.P,B.DEF,{pred:0,seed:4,wall:wall?1:0,n:2});B.setup();
 const f=B.founder(100,100),m=B.founder(mx,my);f.sex=0;m.sex=1;f.eat=m.eat=20;f.r=m.r=1;B.bugs=[f,m];B.breed();const h=B.hist.at(-1);return{n:h.n,nomate:h.nomate}}
{const a=mateTest(100,650),b=mateTest(400,100);ok(a.n===0&&a.nomate>0,`雄蟲在正下方 550 px（x 相同）：不會被當成近距離配偶（後代 ${a.n}、找不到配偶 ${a.nomate} 次）`);ok(b.n>0,`雄蟲在 300 px 外：可以交配（後代 ${b.n}）`)}
{const c=mateTest(650,100,1);ok(c.n===0,`屏障開啟、雄蟲在另一側 550 px：不跨越屏障（後代 ${c.n}）`)}
// 5. 疾病用實際存活個體
function sickRate(kill,epi,dis){const B=make();Object.assign(B.P,B.DEF,{pred:0,seed:7,dis,r0:0});B.setup();
 const bs=B.bugs;for(const b of bs){b.eat=50;b.r=0;b.z=1}for(let i=0;i<kill;i++)bs[i].alive=false;if(epi)B.epi=true;B.breed();const h=B.hist.at(-1);return h.sick/(300-kill-h.heat)}
{const a=sickRate(0,0,100),b=sickRate(150,0,100);ok(Math.abs(a-.9)<.06&&Math.abs(b-.75)<.06,`疾病死亡率隨「實際存活」密度變化：沒人被吃 ${a.toFixed(2)}（預期 0.90 上限），一半被吃 ${b.toFixed(2)}（預期 0.75）`)}
{const e=sickRate(0,1,0);ok(Math.abs(e-.5)<.07,`疾病爆發＝強度 +50、同一公式：疾病強度 0 時爆發死亡率 ${e.toFixed(2)}（預期 0.50）`)}
// 6. 跨區交配指數 NA 條件
{const h=run(make(),{sexual:0},1,5);ok(h.slice(1).every(x=>isNaN(x.RI)&&x.rin===1),'無性生殖：NA（代碼 1）')}
{const h=run(make(),{wall:1},1,5);ok(h.slice(1).every(x=>isNaN(x.RI)&&x.rin===2),'屏障開啟：NA（代碼 2）')}
{const h=run(make(),{n:20,K:15,pred:0},1,5);ok(h.slice(1).every(x=>isNaN(x.RI)&&x.rin===3),`成功交配少於 30 對：NA（代碼 ${[...new Set(h.slice(1).map(x=>x.rin))].join(',')}）`)}
{const B=make();Object.assign(B.P,B.DEF,{pred:0,seed:5});B.setup();for(const b of B.bugs){b.x=b.hx=b.x/4}while(B.gen<2)B.step(.1);const h=B.hist.at(-1);ok(isNaN(h.RI)&&h.rin===4,`參與交配的個體全在左區：NA（代碼 ${h.rin}）`)}
{const h=run(make(),{},1,3);ok(isNaN(h[0].RI)&&h[0].rin===6,'第一代：NA（代碼 6）')}
{const h=run(make(),{pred:0},2,40);const v=h.slice(20).map(x=>x.RIs).filter(Number.isFinite);const m=v.reduce((a,b)=>a+b,0)/v.length;ok(Math.abs(m)<.15,`沒有擇偶偏好時，扣除距離後的指數平均 ${m.toFixed(3)}（應接近 0）`)}
// 7. 雙峰判斷
{const B=make();B.setSeed(3);const g=()=>Math.sqrt(-2*Math.log(1-B.rng()))*Math.cos(6.2832*B.rng());
 const uni=Float32Array.from({length:300},()=>Math.max(0,Math.min(100,50+15*g())));
 const bi=Float32Array.from({length:300},(_,i)=>Math.max(0,Math.min(100,(i%2?20:80)+7*g())));
 const skew=Float32Array.from({length:300},()=>Math.min(100,-Math.log(1-B.rng())*15));
 const flat=Float32Array.from({length:300},()=>B.rng()*100);
 const a=B.colorStats(uni),b=B.colorStats(bi),c=B.colorStats(skew),d=B.colorStats(flat);
 ok(a.bim===0,`常態單峰 → ${a.bim}（BC ${a.bc.toFixed(2)}，谷底比 ${a.vr.toFixed(2)}）`);
 ok(b.bim===1,`明顯雙峰 → ${b.bim}（BC ${b.bc.toFixed(2)}，谷底比 ${b.vr.toFixed(2)}）`);
 ok(c.bim===0,`偏斜單峰不判成雙峰 → ${c.bim}（BC ${c.bc.toFixed(2)}，谷底比 ${c.vr.toFixed(2)}）`);
 ok(d.bim<1,`均勻分布不判成雙峰 → ${d.bim}（BC ${d.bc.toFixed(2)}，谷底比 ${d.vr.toFixed(2)}）`);
 const sm=B.colorStats(Float32Array.from({length:20},()=>50));ok(isNaN(sm.bim),'未到上下限的個體少於 50 隻：雙峰判斷 NA');
 const piles=Float32Array.from({length:300},(_,i)=>i<60?0:i<100?100:B.rng()*100);const e=B.colorStats(piles);
 ok(e.bim===0&&Math.abs(e.e0-.2)<1e-9&&Math.abs(e.e1-2/15)<1e-9,`兩端因上下限堆積（0 有 20%、100 有 13%）、中間平均分布：不判定為雙峰 → ${e.bim}（記錄到達上下限比例 ${e.e0.toFixed(2)}／${e.e1.toFixed(2)}）`);
 const near=Float32Array.from({length:300},(_,i)=>Math.max(.5,Math.min(99.5,(i%2?8:92)+3*g())));const f=B.colorStats(near);ok(f.bim===1,`靠近兩端、但沒有碰到上下限的兩群：仍判定為雙峰 → ${f.bim}（BC ${f.bc.toFixed(2)}，谷底比 ${f.vr.toFixed(2)}）`)}
// 8. 同種子可重現
{const a=run(make(),{selMode:3,selStr:60},11,30),b=run(make(),{selMode:3,selStr:60},11,30);ok(JSON.stringify(a)===JSON.stringify(b),'固定種子結果完全相同')}
console.log(fails?`共 ${fails} 項失敗`:'全部通過');
