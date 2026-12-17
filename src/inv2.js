const fs=require('fs');
const S=fs.readFileSync(require('path').join(__dirname,'sim.js'),'utf8');const NEW=()=>new Function(S+';return{P,DEF,setup,step,get gen(){return gen},get dead(){return dead},get hist(){return hist}}')();
function run(cfg,seed,G){const a=NEW();Object.assign(a.P,a.DEF,cfg);a.P.seed=seed;a.setup();while(a.gen<=G&&!a.dead)a.step(.1);return a.hist}
const ms=a=>{const v=a.filter(Number.isFinite);const m=v.reduce((x,y)=>x+y,0)/v.length;const sd=Math.sqrt(v.reduce((x,y)=>x+(y-m)**2,0)/(v.length-1||1));return m.toFixed(1)+'±'+sd.toFixed(1)};
const out=[];
for(const [nm,cfg] of [['穩定性 強度100%',{pred:0,selMode:2,selStr:100,selOpt:50}],['穩定性 強度50%＋突變率1%',{pred:0,selMode:2,selStr:50,selOpt:50,mutR:1}],['無人為天擇＋突變率1%',{pred:0,mutR:1}]]){
 const R=[1,2,3,4,5,6,7,8,9,10].map(s=>run(cfg,s,100));const at=g=>R.map(h=>h[Math.min(h.length-1,g-1)]);
 const line=`${nm.padEnd(20)} 標準差 第1代 ${ms(at(1).map(x=>x.sdc))}｜第26代 ${ms(at(26).map(x=>x.sdc))}｜第51代 ${ms(at(51).map(x=>x.sdc))}｜第101代 ${ms(at(101).map(x=>x.sdc))}｜數量 ${ms(at(101).map(x=>x.n))}`;console.log(line);out.push(line)}
fs.appendFileSync('inv_out.txt','\n'+out.join('\n'));
