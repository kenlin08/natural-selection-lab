/* ===== 核心：不含畫面，網頁與電腦實驗共用 ===== */
const W=1200,H=700,MIDX=600,GEN=10,CELL=50,COLS=24,ROWS=14,CLW=100,PCOST=2,FK=1.45,PR=220;
let rng=Math.random;
function setSeed(s){let a=s>>>0;rng=function(){a=(a+0x6D2B79F5)|0;let q=Math.imul(a^(a>>>15),1|a);q=(q+Math.imul(q^(q>>>7),61|q))^q;return((q^(q>>>14))>>>0)/4294967296}}
const cl=(x,a,b)=>x<a?a:x>b?b:x,rnd=(a,b)=>a+rng()*(b-a);
const gauss=()=>Math.sqrt(-2*Math.log(1-rng()))*Math.cos(6.2832*rng());
const DEF={bgL:25,bgR:25,T:20,warm:0,rain:100,pol:0,hab:100,K:300,predOn:1,pred:5,palt:.4,ps0:1,pv0:1,dis:0,wall:0,mig:1,imm:0,disp:50,sexual:1,mut:4,sexSel:0,n:300,c:50,cv:18,v:1,z:1,tv:.15,f:1.4,r0:.2,o0:.3,k0:0,selMode:0,selStr:50,selOpt:50,seed:0};
const P={...DEF};
/* 遺傳：每個性狀由 L 個基因座控制，二倍體（共 2L 個等位基因），表現型＝等位基因效應相加 */
const L=6,NT=5,TK=['c','v','z','r','o'],LIM=[[0,100],[.3,2.5],[.4,2.5],[0,1],[0,1]],MS=[5,.045,.045,.025,.025];
const tMean=t=>[P.c,P.v,P.z,P.r0,P.o0][t],tSd=t=>[P.cv,P.tv,P.tv,.08,.08][t],locSd=t=>tSd(t)/Math.sqrt(2*L);
let lastVis=NaN,visS=0,visN=0,bugs=[],foods=[],grid=[],preds=[],gen=1,tm=0,hist=[],dead=false,epi=false,evlog=[],hooks={},lastRI=NaN,lastSel=null,snaps=[],extinct=null,predExt=[],pRound=null;
const cnt={pred:0,starve:0,heat:0,sick:0,sel:0,pborn:0,pdied:0};
const Tnow=()=>P.T+P.warm*(gen-1);
const zopt=()=>cl(1+(20-Tnow())*.04,.4,2.2);
const rainF=()=>cl(P.rain/100,.2,2);
const bgEff=s=>cl((s?P.bgR:P.bgL)+P.pol*.5,0,100);
const sideOf=b=>b.x<MIDX?0:1;
function bgAt(x){if(P.wall)return bgEff(x<MIDX?0:1);const u=cl((x-(MIDX-CLW))/(2*CLW),0,1);return bgEff(0)*(1-u)+bgEff(1)*u}
function bounds(){const f=Math.sqrt(P.hab/100);return{x0:W*(1-f)/2,x1:W-W*(1-f)/2,y0:H*(1-f)/2,y1:H-H*(1-f)/2}}
function pheno(b){for(let t=0;t<NT;t++){let q=0;const o=t*2*L;for(let i=0;i<2*L;i++)q+=b.g[o+i];b[TK[t]]=cl(q,LIM[t][0],LIM[t][1])}}
function mk(g,k,x,y){const b={g,k,x,y,hx:x,hy:y,a:rng()*6.283,eat:0,alive:true,sex:rng()<.5?0:1,w:1,c:0,v:0,z:0,r:0,o:0};pheno(b);return b}
function founder(x,y){
 const g=new Float32Array(NT*2*L);
 for(let t=0;t<NT;t++){const m=tMean(t)/(2*L),sd=locSd(t);for(let i=0;i<2*L;i++)g[t*2*L+i]=m+gauss()*sd}
 return mk(g,Math.max(0,P.k0+(P.k0>0?gauss()*.3:0)),x,y);
}
function mutate(g,mu){for(let t=0;t<NT;t++)for(let i=0;i<2*L;i++)if(rng()<mu)g[t*2*L+i]+=gauss()*MS[t]}
function gamete(mo,fa){
 const g=new Float32Array(NT*2*L);
 for(let t=0;t<NT;t++)for(let j=0;j<L;j++){const o=t*2*L+2*j;g[o]=mo.g[o+(rng()<.5?0:1)];g[o+1]=fa.g[o+(rng()<.5?0:1)]}
 return g;
}
const mean=(a,k)=>{if(!a.length)return NaN;let s=0;for(const b of a)s+=b[k];return s/a.length};
const sdev=(a,k)=>{if(a.length<2)return NaN;const m=mean(a,k);let s=0;for(const b of a)s+=(b[k]-m)**2;return Math.sqrt(s/a.length)};
/* 單因子 ANOVA：η² = SS組間 /（SS組間 + SS組內），依各組實際樣本數加權 */
function eta2(A,B,k){if(A.length<3||B.length<3)return NaN;const nA=A.length,nB=B.length,mA=mean(A,k),mB=mean(B,k),M=(nA*mA+nB*mB)/(nA+nB);
 const sb=nA*(mA-M)**2+nB*(mB-M)**2,sw=nA*sdev(A,k)**2+nB*sdev(B,k)**2;return sb+sw>1e-9?sb/(sb+sw):NaN}
/* 基因層次變異（以體色 c 的 2L 個等位基因計）：gA＝各基因座「等位基因效應值」標準差的平均；gW＝個體內兩份等位基因效應值差的平均（|a1−a2|）。
   基因是連續數值，不是 A/a，所以這不是傳統的等位基因頻率或雜合度。 */
function geneVar(){let n=bugs.length;if(n<2)return{gA:NaN,gW:NaN};let sA=0,sW=0;
 for(let j=0;j<L;j++){let s1=0,s2=0;for(const b of bugs){const a=b.g[2*j],c=b.g[2*j+1];s1+=a+c;s2+=a*a+c*c;sW+=Math.abs(a-c)}const m=s1/(2*n);sA+=Math.sqrt(Math.max(0,s2/(2*n)-m*m))}
 return{gA:sA/L,gW:sW/(n*L)}}
function pick(arr,ws,tot){let r=rng()*tot;for(let i=0;i<arr.length;i++){r-=ws[i];if(r<=0)return arr[i]}return arr[arr.length-1]}
function newPred(){const BD=bounds(),x=rnd(BD.x0,BD.x1),y=rnd(BD.y0,BD.y1);return{x,y,hx:x,hy:y,a:rnd(0,6.28),cd:1,kills:0,s:P.ps0,sp:P.pv0}}
function record(){
 const L=[],R=[];for(const b of bugs)(sideOf(b)?R:L).push(b);
 let mm=0;for(const b of bugs)mm+=Math.abs(b.c-bgAt(b.x));mm=bugs.length?mm/bugs.length:NaN;const gv=geneVar();
 snaps.push({x:Float32Array.from(bugs,b=>b.x),c:Float32Array.from(bugs,b=>b.c)});if(snaps.length>3000)snaps[snaps.length-3001]=null;
 hist.push({gen,wall:P.wall?1:0,mm,gA:gv.gA,gW:gv.gW,sel:cnt.sel,n:bugs.length,nL:L.length,nR:R.length,c:mean(bugs,'c'),cL:mean(L,'c'),cR:mean(R,'c'),bgL:bgEff(0),bgR:bgEff(1),v:mean(bugs,'v'),z:mean(bugs,'z'),zo:zopt(),r:mean(bugs,'r'),o:mean(bugs,'o'),k:mean(bugs,'k'),sdc:sdev(bugs,'c'),Q:eta2(L,R,'c'),RI:lastRI,pred:cnt.pred,starve:cnt.starve,heat:cnt.heat,sick:cnt.sick,T:Tnow(),np:preds.length,ps:mean(preds,'s'),psp:mean(preds,'sp'),pborn:cnt.pborn,pdied:cnt.pdied})
}
function newGen(){
 tm=0;const BD=bounds();foods=[];grid=Array.from({length:COLS*ROWS},()=>[]);
 const nF=Math.round(P.K*FK*rainF()*(1-P.pol/200)*P.hab/100);
 for(let i=0;i<nF;i++){const f={x:rnd(BD.x0+4,BD.x1-4),y:rnd(BD.y0+4,BD.y1-4),dead:false};foods.push(f);grid[((f.y/CELL)|0)*COLS+((f.x/CELL)|0)].push(f)}
 for(const k in cnt)cnt[k]=0;
}
function setup(){
 if(P.seed>0)setSeed(P.seed);else rng=Math.random;
 bugs=[];const BD=bounds();
 for(let i=0;i<P.n;i++)bugs.push(founder(rnd(BD.x0,BD.x1),rnd(BD.y0,BD.y1)));
 preds=[];
 for(let i=0;i<P.pred;i++){const p=newPred();if(P.predOn){p.s=cl(P.ps0+gauss()*.08,.4,2.5);p.sp=cl(P.pv0+gauss()*.08,.5,1.8)}preds.push(p)}
 hist=[];snaps=[];evlog=[];predExt=[];extinct=null;pRound=null;lastVis=NaN;visS=visN=0;gen=1;dead=false;epi=false;lastRI=NaN;newGen();record();
}
function mv(o,sp,dt,x0,x1,y0,y1){
 o.x+=Math.cos(o.a)*sp*dt;o.y+=Math.sin(o.a)*sp*dt;
 if(o.x<x0||o.x>x1){o.a=Math.PI-o.a;o.x=cl(o.x,x0,x1)}
 if(o.y<y0||o.y>y1){o.a=-o.a;o.y=cl(o.y,y0,y1)}
}
function step(dt){
 if(dead)return;
 const BD=bounds();
 if(!P.predOn){while(preds.length<P.pred)preds.push(newPred());if(preds.length>P.pred)preds.length=P.pred}
 for(const b of bugs){
  if(!b.alive)continue;
  const near=(r)=>{let best=null,bd=r*r;
   const cx=cl((b.x/CELL)|0,0,COLS-1),cy=cl((b.y/CELL)|0,0,ROWS-1),k=Math.ceil(r/CELL);
   for(let gx=Math.max(0,cx-k);gx<=Math.min(COLS-1,cx+k);gx++)for(let gy=Math.max(0,cy-k);gy<=Math.min(ROWS-1,cy+k);gy++){
    const cell=grid[gy*COLS+gx];
    for(let i=0;i<cell.length;i++){const f=cell[i];if(f.dead)continue;const q=(f.x-b.x)**2+(f.y-b.y)**2;if(q<bd){bd=q;best=f}}
   }
   return best};
  const best=near(70);
  if(best)b.a=Math.atan2(best.y-b.y,best.x-b.x);
  else{b.a+=gauss()*.2;if(Math.hypot(b.hx-b.x,b.hy-b.y)>120)b.a=Math.atan2(b.hy-b.y,b.hx-b.x)+gauss()*.3}
  let lo=BD.x0,hi=BD.x1;
  if(P.wall){if(b.x<MIDX)hi=MIDX-4;else lo=MIDX+4}
  mv(b,38*b.v,dt,lo,hi,BD.y0,BD.y1);
  /* 移動後以新位置重新找食物並判定是否吃到 */
  const hit=near(4+3*b.z);if(hit){hit.dead=true;b.eat++}
 }
 for(const p of preds){
  p.cd-=dt;let tg=null,bestSc=-1e9;
  if(p.cd<=0)for(const b of bugs){
   if(!b.alive)continue;
   const dx=b.x-p.x,dy=b.y-p.y;if(Math.abs(dx)>200||Math.abs(dy)>200)continue;
   if((b.x-p.hx)**2+(b.y-p.hy)**2>PR*PR)continue; /* 天敵只捕食自己活動範圍內的蟲 */
   const q=Math.hypot(dx,dy);
   const orn=(P.sexual&&b.sex===1)?1+.8*b.o:1;
   const seen=110*(.06+.94*cl((Math.abs(b.c-bgAt(b.x))+30*(p.s-1))/50,0,1))*(.5+.5*b.z)*orn;
   visS+=seen/110;visN++;
   if(q<seen){const sc=seen-q;if(sc>bestSc){bestSc=sc;tg=b}}
  }
  if(tg)p.a=Math.atan2(tg.y-p.y,tg.x-p.x);
  else{p.a+=gauss()*.15;const hx=cl(p.hx,BD.x0,BD.x1),hy=cl(p.hy,BD.y0,BD.y1);if(Math.hypot(hx-p.x,hy-p.y)>PR*.6)p.a=Math.atan2(hy-p.y,hx-p.x)+gauss()*.3}
  mv(p,(tg?62:40)*p.sp,dt,BD.x0,BD.x1,BD.y0,BD.y1);
  /* 移動後以新位置重新計算與獵物的距離再判定捕食 */
  if(tg&&Math.hypot(tg.x-p.x,tg.y-p.y)<8){
   if(rng()<cl(p.sp/(.6+.4*tg.v),.2,1)){tg.alive=false;cnt.pred++;p.kills++;p.cd=1.5+.4*p.kills}else p.cd=.4;
  }
 }
 tm+=dt;if(tm>=GEN)breed();
}
function predRound(){
 if(!P.predOn)return;
 const pm=P.mut/100*1.5,next=[],n0=preds.length;let kills=0,need=0;
 let left=preds.length;
 for(const p of preds){left--;kills+=p.kills;need+=PCOST*(.5+.5*p.s)*(.5+.5*p.sp*p.sp)*(1-P.palt);
  const cost=PCOST*(.5+.5*p.s)*(.5+.5*p.sp*p.sp),gain=p.kills+P.palt*cost;
  if(rng()<cl(gain/cost,0,1)){
   p.kills=0;next.push(p);
   const E=Math.max(0,gain-cost)*.15;let nk=Math.floor(E)+(rng()<E%1?1:0);
   while(nk-->0&&next.length+left<60){cnt.pborn++;const BD=bounds(),x=cl(p.hx+gauss()*60,BD.x0,BD.x1),y=cl(p.hy+gauss()*60,BD.y0,BD.y1);next.push({x,y,hx:x,hy:y,a:rnd(0,6.28),cd:1,kills:0,s:cl(p.s+gauss()*pm,.4,2.5),sp:cl(p.sp+gauss()*pm,.5,1.8)})}
  }else cnt.pdied++;
 }
 pRound={n0,kills,need,prey:bugs.length,vis:lastVis};
 if(n0>0&&next.length===0){
  const r=pRound,per=r.kills/n0,want=r.need/n0;
  let why;
  if(r.prey<P.K*.25)why=`獵物太少：這一代只有 ${r.prey} 隻蟲，天敵找不到足夠的食物`;
  else if(r.vis<.35)why=`蟲的保護色很好：蟲平均只在 ${(r.vis*110).toFixed(0)} px 內才會被看見，天敵很難發現`;
  else why='天敵抓到的蟲不夠，養不活自己';
  predExt.push({gen,n0,per,want,why});
  evlog.push({gen,name:'天敵滅絕',auto:1});
 }
 const wasZero=next.length===0;
 if(P.pred>0&&next.length<2&&rng()<.3){const p=newPred();next.push(p);cnt.pborn++;if(wasZero)evlog.push({gen,name:'外地天敵遷入',auto:1})}
 preds=next;
}
/* 人為天擇（針對體色 c）：傳回存活機率。0=關閉；1=方向性（離目標端越遠越不利）；2=穩定性（接近目標值最有利）；3=分裂性（接近目標值最不利，兩端有利） */
function selFit(c){const S=P.selStr/100,d=c-P.selOpt;
 if(P.selMode===1)return 1-S*Math.min(1,Math.abs(d)/100);
 if(P.selMode===2)return 1-S*(1-Math.exp(-d*d/(2*20*20)));
 if(P.selMode===3)return 1-S*Math.exp(-d*d/(2*20*20));
 return 1}
function breed(){
 lastVis=visN?visS/visN:NaN;visS=visN=0;
 const zo=zopt(),n0=bugs.length,surv=[],nFood=foods.length,dc={pred:cnt.pred,starve:0,heat:0,sick:0,sel:0};
 for(const b of bugs){
  if(!b.alive)continue;
  const need=(.4+.6*b.z*b.v*b.v)*(1+.3*b.r);
  if(rng()>=b.eat/need){cnt.starve++;dc.starve++;continue}
  if(rng()<Math.min(.85,1.2*Math.max(0,Math.abs(b.z-zo)-.15))){cnt.heat++;dc.heat++;continue}
  const dp=Math.min(.9,(P.dis/100)*(1-b.r)*(.5+.5*n0/P.K)+(epi?.5*(1-b.r):0));
  if(rng()<dp){cnt.sick++;dc.sick++;continue}
  if(P.selMode&&rng()>=selFit(b.c)){cnt.sel++;dc.sel++;continue}
  b.w=1+Math.min(2,Math.max(0,b.eat-need)*.4);
  surv.push(b);
 }
 epi=false;
 lastSel={b:mean(bugs,'c'),s:mean(surv,'c'),n:n0,ns:surv.length,pr:cnt.pred};
 const m=P.mut/100,mu=cl(m*(1+P.pol/50),0,.5),BD=bounds();
 let wsum=0;for(const b of surv)wsum+=b.w;
 const N=Math.min(Math.round(P.K*1.5),Math.round(wsum*P.f));
 const kids=[];let cross=0;
 const place=(kid,mo)=>{
  let x=mo.hx+gauss()*P.disp,y=mo.hy+gauss()*P.disp;
  if(P.wall){x=mo.hx<MIDX?cl(x,BD.x0,MIDX-5):cl(x,MIDX+5,BD.x1)}else x=cl(x,BD.x0,BD.x1);
  y=cl(y,BD.y0,BD.y1);kid.x=kid.hx=x;kid.y=kid.hy=y;
 };
 if(P.sexual){
  const Fm=surv.filter(b=>b.sex===0),Ml=surv.filter(b=>b.sex===1);
  if(Fm.length&&Ml.length&&N>0){
   const fws=Fm.map(b=>b.w/(1+.05*b.k));let ft=0;for(const x of fws)ft+=x;
   const base=Ml.map(b=>b.w*Math.exp(P.sexSel*b.o));
   for(let i=0;i<N;i++){
    const mo=pick(Fm,fws,ft);
    const sig=mo.k>.05?40/mo.k:1e9;
    let tot=0;
    const ws=Ml.map((d,j)=>{
     if(P.wall&&(d.hx<MIDX)!==(mo.hx<MIDX))return 0;
     const dc=(d.c-mo.c)/sig,sp=P.wall?1:Math.exp(-(((d.hx-mo.hx)/150)**2))+.02;
     const w=base[j]*Math.exp(-.5*dc*dc)*sp;tot+=w;return w;
    });
    let fa;
    if(tot>1e-12)fa=pick(Ml,ws,tot);
    else if(P.wall)continue; /* 屏障開啟且同側沒有可用雄蟲：跳過這次繁殖，不跨越屏障 */
    else fa=Ml[(rng()*Ml.length)|0];
    if((mo.hx<MIDX)!==(fa.hx<MIDX))cross++;
    const g=gamete(mo,fa);mutate(g,mu);
    const kid=mk(g,Math.max(0,(mo.k+fa.k)/2+gauss()*m*10),0,0);
    place(kid,mo);kids.push(kid);
   }
  }
 }else if(surv.length&&N>0){
  const ws=surv.map(b=>b.w);let tot=0;for(const x of ws)tot+=x;
  for(let i=0;i<N;i++){
   const p=pick(surv,ws,tot);
   const g=Float32Array.from(p.g);mutate(g,mu);
   const kid=mk(g,Math.max(0,p.k+gauss()*m*10),0,0);
   place(kid,p);kids.push(kid);
  }
 }
 let n0s=0;for(const b of surv)if(b.hx<MIDX)n0s++;
 const p0=surv.length?n0s/surv.length:0,E=2*p0*(1-p0);
 lastRI=(P.sexual&&!P.wall&&kids.length>=10&&E>.04)?cl(1-(cross/kids.length)/E,0,1):NaN;
 if(P.wall&&P.mig>0)for(const kd of kids)if(rng()<P.mig/100){kd.x=kd.x<MIDX?rnd(MIDX+5,BD.x1):rnd(BD.x0,MIDX-5);kd.hx=kd.x;kd.hy=kd.y}
 for(let i=0;i<P.imm;i++)kids.push(founder(rnd(BD.x0,BD.x1),rnd(BD.y0,BD.y1)));
 const nFm=surv.filter(b=>b.sex===0).length,nMl=surv.length-nFm;
 if(kids.length===0)extinct=extReport({gen,n0,surv:surv.length,nFm,nMl,N,dc,nFood,np:preds.length,T:Tnow(),zo});
 predRound();
 bugs=kids;gen++;dead=bugs.length===0;
 if(dead)evlog.push({gen:gen-1,name:'蟲族群滅絕',auto:1});
 record();
 if(hooks.gen)hooks.gen(gen);
 newGen();
}
/* 蟲族群滅絕報告：最後一代發生了什麼，以及最近幾代的趨勢 */
function extReport(r){
 const CN={pred:'被天敵吃掉',starve:'餓死',heat:'溫度不適',sick:'疾病',sel:'人為天擇'};
 const ds=Object.entries(r.dc).filter(e=>e[1]>0).sort((a,b)=>b[1]-a[1]);
 let direct;
 if(r.surv===0)direct=`第 ${r.gen} 代的 ${r.n0} 隻蟲全部在繁殖前死亡`;
 else if(P.sexual&&(r.nFm===0||r.nMl===0))direct=`第 ${r.gen} 代只剩 ${r.surv} 隻存活，而且全是${r.nFm?'雌':'雄'}性，找不到配偶，無法繁殖`;
 else if(P.sexual&&P.wall)direct=`第 ${r.gen} 代剩 ${r.surv} 隻存活，但屏障兩側都找不到同側的異性配偶，無法繁殖`;
 else direct=`第 ${r.gen} 代剩 ${r.surv} 隻存活，但營養太差，生不出後代`;
 const recent=hist.slice(-6),trend=recent.map(h=>h.n);
 const sum={pred:0,starve:0,heat:0,sick:0,sel:0};for(const h of recent)for(const k in sum)sum[k]+=h[k]||0;for(const k in sum)sum[k]+=r.dc[k];
 const tot=Object.values(sum).reduce((a,b)=>a+b,0),main=Object.entries(sum).filter(e=>e[1]>0).sort((a,b)=>b[1]-a[1]);
 const ctx=[];
 const peak=Math.max(r.n0,...trend);
 if(r.nFood<peak*.8)ctx.push(`食物不夠：每代只有 ${r.nFood} 份食物，最近幾代族群最多曾有 ${peak} 隻（降雨、污染、棲地面積、環境負載力都會影響食物量）`);
 if(Math.abs(Tnow()-20)>=6||P.warm)ctx.push(`氣溫 ${Tnow().toFixed(1)}°C，最適體型變成 ${r.zo.toFixed(2)}，體型跟不上就會因溫度死亡`);
 if(r.np>=10)ctx.push(`天敵很多（${r.np} 隻）`);
 if(P.dis>0)ctx.push(`疾病強度 ${P.dis}`);
 if(P.pol>0)ctx.push(`污染 ${P.pol}：背景變深、食物變少、突變率上升（本模擬的假設）`);
 if(P.hab<100)ctx.push(`棲地只剩 ${P.hab}%`);
 const evs=evlog.filter(e=>!e.auto&&e.gen>=r.gen-5).map(e=>`第${e.gen}代${e.name}`);if(evs.length)ctx.push('最近發生的事件：'+evs.join('、'));
 return{gen:r.gen,direct,last:ds.map(([k,v])=>`${CN[k]} ${v}`).join('、')||'無',
  main:main.slice(0,3).map(([k,v])=>`${CN[k]}（${Math.round(v/tot*100)}%）`).join('、')||'無',trend,ctx};
}
const EVN={bottleneck:'瓶頸事件（約90%死亡）',epidemic:'疾病爆發',predator:'天敵入侵（+4隻）',pollution:'污染爆發（+60）',flip:'背景反轉',heat:'氣溫驟升（+8°C）'};
function evt(name){
 if(name==='bottleneck'){
  const a=bugs.filter(b=>b.alive);
  for(let i=a.length-1;i>0;i--){const j=(rng()*(i+1))|0;[a[i],a[j]]=[a[j],a[i]]}
  bugs=a.slice(0,Math.max(2,Math.round(a.length*.1)));
 }else if(name==='epidemic')epi=true;
 else if(name==='predator'){if(P.predOn){for(let i=0;i<4&&preds.length<60;i++)preds.push(newPred())}else P.pred=Math.min(40,P.pred+4)}
 else if(name==='pollution')P.pol=Math.min(100,P.pol+60);
 else if(name==='flip'){P.bgL=100-P.bgL;P.bgR=100-P.bgR}
 else if(name==='heat')P.T=Math.min(40,P.T+8);
 evlog.push({gen,name:EVN[name]});
}
