/* 差一代檢查：同一次模擬中，直接數「第 g 代個體」的死亡，和網頁記錄（hist）同名欄位比較 */
const {make}=require('./instr.js');
const x=make();Object.assign(x.P,x.DEF,{selMode:2,selStr:50});x.P.seed=1;x.setup();while(x.gen<=4)x.step(.1);
const h=x.hist;
console.log('網頁記錄第 g 列 | 該列的被吃/餓死/溫度/指定選汰 | 實際在第 g 代發生的（量測版直接計數）| 實際在第 g−1 代發生的');
for(let i=0;i<4;i++){const row=h[i],own=h[i+1]&&h[i+1].br,prev=row.br;
 const fmt=d=>d?`${d.pred}/${d.starve}/${d.heat}/${d.sel}`:'（無：第 1 代之前沒有個體）';
 console.log(`第 ${row.gen} 代 | ${row.pred}/${row.starve}/${row.heat}/${row.sel} | ${fmt(own&&own.dc)} | ${fmt(prev&&prev.dc)}`)}
console.log('\n跨區交配指數：網頁第 g 列的 RI，與量測版記在第 g 代繁殖時算出的 RI');
for(let i=1;i<4;i++)console.log(`第 ${h[i].gen} 列 RI=${h[i].RI.toFixed(4)}；第 ${h[i].gen-1} 代繁殖時算出 ${h[i].br.RI.toFixed(4)}；第 ${h[i].gen} 代繁殖時算出 ${h[i+1]?h[i+1].br.RI.toFixed(4):'—'}`);
