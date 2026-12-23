/* 執行 V2.2.2 研究模擬（設定依 PLAN.md）：node run.js exp1 exp4 …
   每項實驗輸出 raw/<代號>.json：每組 × 種子 501–530 的每代記錄、事件計數與分布。 */
const H=require('./harness.js'),fs=require('fs'),path=require('path');
const SEEDS=Array.from({length:30},(_,i)=>501+i);
const EXP={
 exp1:{name:'實驗一：三種天擇比較',G:100,groups:[['無指定選汰',{pred:0,selMode:0}],['方向性',{pred:0,selMode:1,selDir:1,selStr:50}],
  ['穩定性',{pred:0,selMode:2,selOpt:50,selStr:50}],['分裂性',{pred:0,selMode:3,selOpt:50,selStr:50}]]},
 exp2:{name:'實驗二：天敵與保護色',G:100,groups:[['有天敵',{}],['無天敵',{pred:0}]]},
 exp4:{name:'實驗四：族群大小與遺傳漂變',G:100,groups:[['小族群',{n:50,K:100,pred:0,mutR:0,tv:0}],['大族群',{n:300,K:300,pred:0,mutR:0,tv:0}]]},
 exp5:{name:'實驗五：地理隔離與族群分化',G:120,removeWallAt:100,distGens:[0,25,50,75,100,110,120],
  groups:[['有屏障',{bgL:15,bgR:85,wall:1,mig:.5}],['無屏障',{bgL:15,bgR:85,mig:.5}]]},
 exp6:{name:'實驗六：突變與遺傳變異',G:100,groups:[['突變率 4%',{}],['突變率 0',{mutR:0}]]}};
fs.mkdirSync(path.join(__dirname,'raw'),{recursive:true});
for(const id of process.argv.slice(2)){
 const E=EXP[id];if(!E)throw new Error('沒有這個實驗：'+id);
 const t0=Date.now(),out={exp:id,name:E.name,model:'src/sim.js V2.2.2',seeds:SEEDS,G:E.G,removeWallAt:E.removeWallAt??null,startedAt:new Date().toISOString(),groups:[]};
 for(const [gname,cfg] of E.groups){
  const runs=[];
  for(const s of SEEDS){runs.push(H.runOne(cfg,s,E.G,{removeWallAt:E.removeWallAt,distGens:E.distGens}))}
  out.groups.push({name:gname,cfg,runs});
  console.log(`${id} ${gname} 完成（${((Date.now()-t0)/1000).toFixed(0)} 秒）`);
 }
 out.finishedAt=new Date().toISOString();out.seconds=(Date.now()-t0)/1000;
 fs.writeFileSync(path.join(__dirname,'raw',id+'.json'),JSON.stringify(out));
 console.log(`${id} 寫入 raw/${id}.json`);
}
