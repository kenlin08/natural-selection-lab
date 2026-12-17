const fs=require('fs');const d=__dirname;
fs.writeFileSync(d+'/evo.html',fs.readFileSync(d+'/evo.src.html','utf8').replace('/*@CORE@*/',()=>fs.readFileSync(d+'/sim.js','utf8')));
console.log('built',fs.statSync(d+'/evo.html').size);
