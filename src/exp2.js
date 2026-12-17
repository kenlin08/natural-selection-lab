const fs=require('fs');const {make,run}=require('./lib.js');const out=[];const P=(...a)=>{const l=a.join(' ');console.log(l);out.push(l)};
const f=x=>Number.isFinite(x)?x.toFixed(0):'-';
P('【預設設定（有天敵）長期穩定性：6 個種子 × 150 代】');
for(const s of [1,2,3,4,5,6]){const h=run(make(),{},s,151);const t=h.slice(30);const av=k=>t.reduce((a,b)=>a+b[k],0)/t.length;
 P(`種子 ${s}：到第 ${h.at(-1).gen} 代${h.at(-1).n?'':'（滅絕）'}；第31代後 蟲 ${Math.min(...t.map(x=>x.n))}–${Math.max(...t.map(x=>x.n))}（平均 ${av('n').toFixed(0)}）、天敵 ${Math.min(...t.map(x=>x.np))}–${Math.max(...t.map(x=>x.np))}（平均 ${av('np').toFixed(1)}）、平均體色 ${h.at(-1).c.toFixed(1)}（背景 25）、挑剔度 ${h.at(-1).k.toFixed(2)}`)}
P('\n【左淺 15／右深 85：兩邊是否都維持保護色（8 個種子 × 100 代；最後左右平均體色與背景差都 < 25 算維持）】');
for(const [nm,cfg] of [['沒有屏障',{bgL:15,bgR:85}],['有屏障（遷徙 0.5%）',{bgL:15,bgR:85,wall:1,mig:.5}]]){let ok=0;const r=[];
 for(const s of [1,2,3,4,5,6,7,8]){const h=run(make(),cfg,s,101),L=h.at(-1),good=L.n&&Math.abs(L.cL-15)<25&&Math.abs(L.cR-85)<25;if(good)ok++;
  const ext=h.filter(x=>x.nL===0||x.nR===0).length;r.push(`${f(L.cL)}/${f(L.cR)}${good?'✓':'✗'}${ext?'(有'+ext+'代某區無蟲)':''}`)}
 P(`${nm}：${ok}/8 維持｜${r.join(' ')}`)}
fs.writeFileSync('exp2_out.txt',out.join('\n'));
