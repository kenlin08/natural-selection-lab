const vm=require('vm'),fs=require('fs');
exports.make=function(){const ctx=vm.createContext({Math,console});vm.runInContext(fs.readFileSync(__dirname+'/sim.js','utf8'),ctx);return ctx};
exports.run=function(ctx,cfg,seed,G,hookSrc){
 const code=`(function(cfg,seed,G,hookSrc){Object.assign(P,DEF,cfg);setSeed(seed);hooks.gen=hookSrc?eval(hookSrc):null;setup();let guard=0;while(gen<G&&!dead&&guard++<1e7)step(.1);return hist})`;
 return vm.runInContext(code,ctx)(cfg,seed,G,hookSrc);
};
