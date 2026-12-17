/* 把 sim.js 嵌進 evo.src.html，產生單一檔案 evo.html（同時放一份文字版給背景運算 Web Worker 使用） */
const fs=require('fs');const d=__dirname,core=fs.readFileSync(d+'/sim.js','utf8');
fs.writeFileSync(d+'/evo.html',fs.readFileSync(d+'/evo.src.html','utf8').replace('/*@CORE@*/',()=>core).replace('/*@CORESTR@*/',()=>JSON.stringify(core)));
console.log('built',fs.statSync(d+'/evo.html').size);
