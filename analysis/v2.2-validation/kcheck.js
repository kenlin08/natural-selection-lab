/* 事後補充：實驗三兩組在第 101 代的平均擇偶挑剔度（不是事先寫定的指標） */
const {make}=require('./instr.js');const S=require('./stats.js');
const out={};
for(const [grp,cfg] of [['有屏障',{bgL:15,bgR:85,wall:1,mig:.5}],['沒有屏障',{bgL:15,bgR:85}]]){out[grp]=[];
 for(const s of [...Array.from({length:20},(_,i)=>201+i),...Array.from({length:20},(_,i)=>321+i)]){const x=make();Object.assign(x.P,x.DEF,cfg);x.P.seed=s;x.setup();while(x.gen<=100&&!x.dead)x.step(.1);out[grp].push(x.hist.at(-1).k)}}
for(const g in out)console.log(g,'第101代平均擇偶挑剔度',S.mean(out[g]).toFixed(2),'±',S.sd(out[g]).toFixed(2),'最大',Math.max(...out[g]).toFixed(2),'（40 個種子；挑剔度 1 相當於只在體色相差約 40 以內明顯偏好）');
