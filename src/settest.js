/* 每個設定都會影響模擬：同一個種子，只改一個設定，跑 4 代，記錄必須和基準不同 */
const {make,run}=require('./lib.js');const D=make().DEF;
const alt={bgL:80,bgR:70,T:30,warm:.3,rain:50,pol:50,hab:60,K:200,predOn:0,pred:15,palt:.9,ps0:1.8,pv0:1.4,pmut:.2,dis:60,wall:1,imm:10,disp:150,sexual:0,mutR:12,mutS:2.5,sexSel:4,n:150,c:80,cv:5,v:1.6,z:1.5,tv:.35,f:2,r0:.8,o0:.9,k0:5,selMode:2,selStr:90,selOpt:20,selDir:-1,mig:15};
const pre={mig:{wall:1},selDir:{selMode:1},selStr:{selMode:1},selOpt:{selMode:2},sexSel:{},pmut:{},palt:{}};
let fail=0;
for(const k of Object.keys(D)){if(k==='seed')continue;if(!(k in alt)){console.log('未測：',k);fail++;continue}
 const b=pre[k]||{};const h0=JSON.stringify(run(make(),{...b},5,5)),h1=JSON.stringify(run(make(),{...b,[k]:alt[k]},5,5));
 const okk=h0!==h1;if(!okk)fail++;console.log((okk?'有作用':'沒作用！')+'  '+k+(Object.keys(b).length?'（前提 '+JSON.stringify(b)+'）':''))}
console.log(fail?'有 '+fail+' 項未通過':'所有設定都會改變模擬結果');
