const fs=require('fs');
const load=f=>{const S=fs.readFileSync(require('path').join(__dirname,f),'utf8');return()=>new Function(S+';return{P,DEF,setup,step,get gen(){return gen},get dead(){return dead},get hist(){return hist}}')()};
const NEW=load('sim.js'),OLD=load('sim_v21.js');
function run(mk,cfg,seed,G){const a=mk();Object.assign(a.P,a.DEF,cfg);a.P.seed=seed;a.setup();while(a.gen<=G&&!a.dead)a.step(.1);return a.hist}
const seeds=[1,2,3,4,5,6,7,8,9,10],G=100;
const ms=a=>{const v=a.filter(Number.isFinite);const m=v.reduce((x,y)=>x+y,0)/v.length;const sd=Math.sqrt(v.reduce((x,y)=>x+(y-m)**2,0)/(v.length-1||1));return m.toFixed(1)+'±'+sd.toFixed(1)};
const base={pred:0,selMode:2,selStr:50,selOpt:50};
const rows=[['無人為天擇（對照）',NEW,{pred:0}],['V2.1 舊版：穩定性',OLD,base],['V2.2：穩定性',NEW,base],['V2.2：穩定性＋無性生殖',NEW,{...base,sexual:0}],['V2.2：穩定性＋突變率 0',NEW,{...base,mutR:0}],['V2.2：穩定性＋起始挑剔度 3',NEW,{...base,k0:3}]];
const out=[];
for(const [nm,mk,cfg] of rows){const R=seeds.map(s=>run(mk,cfg,s,G));
 const at=g=>R.map(h=>h[Math.min(h.length-1,g-1)]);
 const line=`${nm.padEnd(22)} 標準差 第1代 ${ms(at(1).map(x=>x.sdc))}｜第26代 ${ms(at(26).map(x=>x.sdc))}｜第51代 ${ms(at(51).map(x=>x.sdc))}｜第101代 ${ms(at(101).map(x=>x.sdc))}｜平均體色 ${ms(at(101).map(x=>x.c))}｜挑剔度 ${ms(at(101).map(x=>x.k))}｜數量 ${ms(at(101).map(x=>x.n))}`;
 console.log(line);out.push(line)}
fs.writeFileSync('inv_out.txt',out.join('\n'));
