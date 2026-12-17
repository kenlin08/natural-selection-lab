/* 在 Node.js 用同一份 sim.js 跑模擬（不開網頁）。每次 make() 都是一個獨立的模擬。 */
const fs=require('fs');const SRC=fs.readFileSync(__dirname+'/sim.js','utf8');
exports.make=function(){return new Function(SRC+`;return{P,DEF,setup,step,breed,runOne,colorStats,selFit,mutate,gamete,mk,founder,setSeed,MS,NT,L,TK,
 get gen(){return gen},get dead(){return dead},get hist(){return hist},get bugs(){return bugs},set bugs(v){bugs=v},get snaps(){return snaps},
 get extinct(){return extinct},get predExt(){return predExt},get regExt(){return regExt},get evlog(){return evlog},get rng(){return rng},set epi(v){epi=v}}`)()};
/* 跑到第 G 代（G−1 次繁殖），回傳每代記錄 */
exports.run=function(api,cfg,seed,G){Object.assign(api.P,api.DEF,cfg);api.P.seed=seed;api.setup();let guard=0;while(api.gen<G&&!api.dead&&guard++<1e7)api.step(.1);return api.hist};
