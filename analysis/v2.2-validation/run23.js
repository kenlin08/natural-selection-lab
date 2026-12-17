/* 實驗二（天敵配對）與實驗三（地理隔離配對），依 PLAN.md */
const fs=require('fs');const {make}=require('./instr.js');
const f=v=>Number.isFinite(v)?+v.toFixed(4):'';
function run(cfg,seed,G,contact){const x=make();Object.assign(x.P,x.DEF,cfg);x.P.seed=seed;x.setup();while(x.gen<=G&&!x.dead)x.step(.1);
 if(contact&&!x.dead){x.P.wall=0;while(x.gen<=G+contact&&!x.dead)x.step(.1)}return x}
/* 實驗二 */
const rows2=[],sum2={};
const H2='組別,種子,代,平均體色,平均體色與背景的絕對差,平均保護色差異(每隻蟲與所在背景差的平均),體色標準差,族群數量,天敵數(該代開始時),本代天敵造成的死亡,本代出生數';
for(const [setName,seeds] of [['重現種子101-120',Array.from({length:20},(_,i)=>101+i)],['新種子301-320',Array.from({length:20},(_,i)=>301+i)]]){
 sum2[setName]={};
 for(const [grp,cfg] of [['有天敵',{}],['沒有天敵',{pred:0}]]){const out=[];
  for(const s of seeds){const x=run(cfg,s,100,0),h=x.hist;
   for(let i=0;i<h.length;i++){const c=h[i],b=h[i+1]&&h[i+1].br;rows2.push([grp,s,c.gen,f(c.c),f(Math.abs(c.c-25)),f(c.mm),f(c.sdc),c.n,c.np,b?b.dc.pred:'',b?b.births:''].join(','))}
   const L=h[h.length-1];out.push({seed:s,gen:L.gen,c:L.c,absd:Math.abs(L.c-25),mm:L.mm,sdc:L.sdc,n:L.n,np:L.np,predDeaths:h.slice(1).map(r=>r.br?r.br.dc.pred:NaN),absTraj:h.map(r=>Math.abs(r.c-25)),mmTraj:h.map(r=>r.mm),nTraj:h.map(r=>r.n)})}
  sum2[setName][grp]=out;console.log(new Date().toISOString().slice(11,19),'exp2',setName,grp)}}
fs.writeFileSync('exp2_每代原始數據.csv','\ufeff'+H2+'\n'+rows2.join('\n'));fs.writeFileSync('exp2_summary.json',JSON.stringify(sum2));
/* 實驗三 */
const rows3=[],sum3={};
const H3='組別,種子,代,這一代有沒有屏障,左區平均體色,右區平均體色,左區差距|cL-15|,右區差距|cR-85|,兩區平均差距,左右區域體色差異η2,左區數量,右區數量,族群數量,本代成功交配對數,本代跨區配對數,實際跨區比例O,隨機交配預期比例E,跨區交配減少指數RI,依距離預期比例Es,扣除距離後的跨區交配減少RIs,RI的NA代碼,RIs的NA代碼,平均保護色差異';
for(const [setName,seeds] of [['重現種子201-220',Array.from({length:20},(_,i)=>201+i)],['新種子321-340',Array.from({length:20},(_,i)=>321+i)]]){
 sum3[setName]={};
 for(const [grp,cfg] of [['有屏障',{bgL:15,bgR:85,wall:1,mig:.5}],['沒有屏障',{bgL:15,bgR:85}]]){const out=[];
  for(const s of seeds){const x=run(cfg,s,100,10),h=x.hist;
   const rec=h.map((c,i)=>{const b=h[i+1]&&h[i+1].br;const E=b&&b.nEv?((b.fL/b.nEv)*(1-b.mL/b.nEv)+(1-b.fL/b.nEv)*(b.mL/b.nEv)):NaN;
    const dl=Math.abs(c.cL-15),dr=Math.abs(c.cR-85);return{gen:c.gen,wall:c.wall,cL:c.cL,cR:c.cR,dl,dr,avg:(dl+dr)/2,Q:c.Q,nL:c.nL,nR:c.nR,n:c.n,nEv:b?b.nEv:NaN,cross:b?b.cross:NaN,O:b&&b.nEv?b.cross/b.nEv:NaN,E,RI:b?b.RI:NaN,Es:b?b.Es:NaN,RIs:b?b.RIs:NaN,rin:b?b.rin:'',risn:b?b.risn:'',mm:c.mm,bwall:b?b.wall:NaN}});
   for(const r of rec)rows3.push([grp,s,r.gen,r.wall,f(r.cL),f(r.cR),f(r.dl),f(r.dr),f(r.avg),f(r.Q),r.nL,r.nR,r.n,Number.isFinite(r.nEv)?r.nEv:'',Number.isFinite(r.cross)?r.cross:'',f(r.O),f(r.E),f(r.RI),f(r.Es),f(r.RIs),r.rin,r.risn,f(r.mm)].join(','));
   const at=g=>rec.find(r=>r.gen===g);out.push({seed:s,g101:at(101),rec,lastGen:rec[rec.length-1].gen})}
  sum3[setName][grp]=out;console.log(new Date().toISOString().slice(11,19),'exp3',setName,grp)}}
fs.writeFileSync('exp3_每代原始數據.csv','\ufeff'+H3+'\n'+rows3.join('\n'));fs.writeFileSync('exp3_summary.json',JSON.stringify(sum3));
console.log('實驗二、三完成');
