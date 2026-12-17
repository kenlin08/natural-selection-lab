/* 實驗一：沒有天敵時族群為什麼下降（依 PLAN.md） */
const fs=require('fs');const {make}=require('./instr.js');
const TI={c:0,v:1,z:2,r:3,o:4,k:5};
function runOne(cfg,seed,G,off){const x=make();Object.assign(x.P,x.DEF,{pred:0},cfg);x.P.seed=seed;for(const t of off)x.MS[TI[t]]=0;x.setup();while(x.gen<=G&&!x.dead)x.step(.1);return x.hist}
const rows=[];const HEAD='條件,種子,代,普查數量,本代出生數(下一代數量),被吃,餓死,溫度,疾病,指定選汰,存活到繁殖,找不到配偶,子代目標數,子代上限,存活個體平均吃到,存活個體平均需求,食物份數,剩餘食物,速度平均,速度標準差,體型平均,體型標準差,抗病力平均,抗病力標準差,鮮豔度平均,鮮豔度標準差,挑剔度平均,挑剔度標準差,體色平均,體色標準差,普查個體平均需求';
const f=v=>Number.isFinite(v)?+v.toFixed(4):'';
const summ={};
function doCond(name,cfg,seeds,G,off){const res=[];
 for(const s of seeds){const h=runOne(cfg,s,G,off);res.push({seed:s,h});
  for(let i=0;i<h.length;i++){const c=h[i],b=h[i+1]&&h[i+1].br;/* 第 i+1 代的普查＋該代的出生與死亡（記在下一列的 br） */
   rows.push([name,s,c.gen,c.n,b?b.births:'',b?b.dc.pred:'',b?b.dc.starve:'',b?b.dc.heat:'',b?b.dc.sick:'',b?b.dc.sel:'',b?b.surv:'',b?b.noMate:'',b?b.N:'',b?b.cap:'',b?f(b.eatMean):'',b?f(b.needMean):'',b?b.nFood:'',b?b.foodLeft:'',f(c.v),f(c.sd_v),f(c.z),f(c.sd_z),f(c.r),f(c.sd_r),f(c.o),f(c.sd_o),f(c.k),f(c.sd_k),f(c.c),f(c.sdc),f(c.needC)].join(','))}}
 summ[name]={cfg,seeds,G,off,res:res.map(({seed,h})=>({seed,n:h.map(x=>x.n),v:h.map(x=>x.v),sdv:h.map(x=>x.sd_v),z:h.map(x=>x.z),sdz:h.map(x=>x.sd_z),r:h.map(x=>x.r),k:h.map(x=>x.k),needC:h.map(x=>x.needC),
  br:h.map(x=>x.br?{births:x.br.births,surv:x.br.surv,n0:x.br.n0,dc:x.br.dc,noMate:x.br.noMate,N:x.br.N,cap:x.br.cap,eat:x.br.eatMean,need:x.br.needMean,nAlive:x.br.nAlive,food:x.br.nFood,left:x.br.foodLeft}:null)}))};
 console.log(new Date().toISOString().slice(11,19),name,'done');}
const S10=[1,2,3,4,5,6,7,8,9,10],S20=Array.from({length:20},(_,i)=>11+i);
for(const m of [0,1,2,4])doCond(`A 突變率${m}%`,{mutR:m},S10,200,[]);
for(const [nm,off] of [['體色',['c']],['速度',['v']],['體型',['z']],['抗病力',['r']],['鮮豔度',['o']],['挑剔度',['k']],['速度＋體型',['v','z']]])doCond(`B 關閉${nm}突變`,{mutR:4},S10,100,off);
for(const [nm,off] of [['速度體型都不能變',['v','z']],['只有體型能變',['v']],['只有速度能變',['z']]])doCond(`C ${nm}`,{mutR:4,tv:0},S10,100,off);
doCond('D 突變率0%（新種子）',{mutR:0},S20,100,[]);doCond('D 突變率4%（新種子）',{mutR:4},S20,100,[]);
doCond('D 速度體型都不能變（新種子）',{mutR:4,tv:0},S20,100,['v','z']);doCond('D 只有速度能變（新種子）',{mutR:4,tv:0},S20,100,['z']);
fs.writeFileSync('exp1_每代原始數據.csv','\ufeff'+HEAD+'\n'+rows.join('\n'));fs.writeFileSync('exp1_summary.json',JSON.stringify(summ));
console.log('實驗一完成');
