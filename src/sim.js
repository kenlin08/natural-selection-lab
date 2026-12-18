/* ===== 核心：不含畫面，網頁、背景運算（Web Worker）與電腦實驗共用同一份程式 ===== */
const W=1200,H=700,MIDX=600,GEN=10,CELL=50,COLS=24,ROWS=14,CLW=100,PCOST=2,FK=1.45,PR=220,MATE_R=150,OMEGA=20,NBX=24;
let rng=Math.random;
function setSeed(s){let a=s>>>0;rng=function(){a=(a+0x6D2B79F5)|0;let q=Math.imul(a^(a>>>15),1|a);q=(q+Math.imul(q^(q>>>7),61|q))^q;return((q^(q>>>14))>>>0)/4294967296}}
const cl=(x,a,b)=>x<a?a:x>b?b:x,rnd=(a,b)=>a+rng()*(b-a);
const gauss=()=>Math.sqrt(-2*Math.log(1-rng()))*Math.cos(6.2832*rng());
const DEF={bgL:25,bgR:25,T:20,warm:0,rain:100,pol:0,hab:100,K:300,predOn:1,pred:5,palt:.4,ps0:1,pv0:1,pmut:.06,dis:0,wall:0,mig:1,imm:0,disp:50,sexual:1,mutR:4,mutS:1,sexSel:0,n:300,c:50,cv:18,v:1,z:1,tv:.15,f:1.4,r0:.2,o0:.3,k0:0,selMode:0,selDir:1,selStr:50,selOpt:50,seed:0};
const P={...DEF};
/* 遺傳：每個性狀由 L 個基因座控制，二倍體（共 2L 個等位基因），表現型＝等位基因效應相加，再限制在合理範圍內。
   性狀：c 體色、v 速度、z 體型、r 抗病力、o 鮮豔度、k 擇偶挑剔度。MS＝各性狀「一次突變」的基本幅度（標準差）。 */
const L=6,NT=6,TK=['c','v','z','r','o','k'],LIM=[[0,100],[.3,2.5],[.4,2.5],[0,1],[0,1],[0,10]],MS=[5,.045,.045,.025,.025,.1];
const tMean=t=>[P.c,P.v,P.z,P.r0,P.o0,P.k0][t],tSd=t=>[P.cv,P.tv,P.tv,.08,.08,P.k0>0?.3:0][t],locSd=t=>tSd(t)/Math.sqrt(2*L);
let lastVis=NaN,visS=0,visN=0,bugs=[],foods=[],grid=[],preds=[],gen=1,tm=0,hist=[],dead=false,epi=false,evlog=[],hooks={},lastRI=NaN,lastRIn=1,lastRIs=NaN,lastRIsn=1,lastNoMate=0,lastSurvS=[0,0],snaps=[],extinct=null,predExt=[],regExt=[],pRound=null;
const CK=['pred','starve','heat','sick','sel'];
const cnt={pred:0,starve:0,heat:0,sick:0,sel:0,pborn:0,pdied:0};
const cntS=[{pred:0,starve:0,heat:0,sick:0,sel:0},{pred:0,starve:0,heat:0,sick:0,sel:0}];
const Tnow=()=>P.T+P.warm*(gen-1);
const zopt=()=>cl(1+(20-Tnow())*.04,.4,2.2);
const rainF=()=>cl(P.rain/100,.2,2);
const bgEff=s=>cl((s?P.bgR:P.bgL)+P.pol*.5,0,100);
const sideOf=b=>b.x<MIDX?0:1;
function bgAt(x){if(P.wall)return bgEff(x<MIDX?0:1);const u=cl((x-(MIDX-CLW))/(2*CLW),0,1);return bgEff(0)*(1-u)+bgEff(1)*u}
function bounds(){const f=Math.sqrt(P.hab/100);return{x0:W*(1-f)/2,x1:W-W*(1-f)/2,y0:H*(1-f)/2,y1:H-H*(1-f)/2}}
function pheno(b){for(let t=0;t<NT;t++){let q=0;const o=t*2*L;for(let i=0;i<2*L;i++)q+=b.g[o+i];b[TK[t]]=cl(q,LIM[t][0],LIM[t][1])}}
function mk(g,x,y){const b={g,x,y,hx:x,hy:y,a:rng()*6.283,eat:0,alive:true,sex:rng()<.5?0:1,w:1,c:0,v:0,z:0,r:0,o:0,k:0};pheno(b);return b}
function founder(x,y){
 const g=new Float32Array(NT*2*L);
 for(let t=0;t<NT;t++){const m=tMean(t)/(2*L),sd=locSd(t);for(let i=0;i<2*L;i++)g[t*2*L+i]=m+gauss()*sd}
 return mk(g,x,y);
}
/* 突變只作用在基因（等位基因效應值），不直接改表現型：
   每個等位基因各自以「突變率 rate」的機率發生突變；發生時，效應值加上 N(0, MS×突變幅度倍數 size)。兩個參數互相獨立。 */
function mutate(g,rate,size){for(let t=0;t<NT;t++){const s=MS[t]*size;for(let i=0;i<2*L;i++)if(rng()<rate)g[t*2*L+i]+=gauss()*s}}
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
/* 體色分布統計：平均、標準差、淺（<33.3）／中（33.3–66.7）／深（>66.7）比例，以及雙峰判斷。
   體色有上下限（0 與 100），超出範圍的基因型都表現為 0 或 100，會在兩端「堆積」。這種堆積是上下限造成的，
   所以另外記錄到達上下限的比例 e0（=0）、e1（=100），雙峰判斷只用「沒有到達上下限」的個體（至少 50 隻，否則 NA）：
   ① 谷底比（必要條件）：20 格（每格 5）直方圖以 [1,2,3,2,1] 平滑後（減少隨機起伏造成的假谷底），找一個位置當「谷底」，兩側各至少有 10% 的個體，
      谷底高度 ÷ 兩側最高峰中較矮者 ≤ 0.5，代表中間明顯凹下去。
   ② 雙峰係數 BC＝(G1²+1)/(G2+3(n−1)²/((n−2)(n−3)))，G1、G2 為校正後的偏態與超額峰度；BC > 5/9≈0.555 提示雙峰。
   ①② 都成立＝雙峰（1）；只有 ① 成立＝不確定（0.5）；① 不成立＝沒有明顯雙峰（0）。
   （偏斜很嚴重的單峰分布 BC 也可能 > 0.555，所以 BC 只當輔助，不能單獨判定雙峰。） */
function colorStats(cs){
 const n=cs.length;if(!n)return{n:0,m:NaN,sd:NaN,pL:NaN,pM:NaN,pD:NaN,e0:NaN,e1:NaN,bc:NaN,vr:NaN,bim:NaN};
 let s=0;for(const c of cs)s+=c;const m=s/n;let m2=0,nl=0,nd=0,n0=0,n1=0;
 for(const c of cs){m2+=(c-m)**2;if(c<100/3)nl++;else if(c>200/3)nd++;if(c<=0)n0++;else if(c>=100)n1++}
 m2/=n;
 const ins=[];for(const c of cs)if(c>0&&c<100)ins.push(c);const ni=ins.length;
 let bc=NaN,vr=NaN;
 if(ni>=50){
  let si=0;for(const c of ins)si+=c;const mi=si/ni;let q2=0,q3=0,q4=0;for(const c of ins){const d=c-mi,d2=d*d;q2+=d2;q3+=d2*d;q4+=d2*d2}q2/=ni;q3/=ni;q4/=ni;
  if(q2>1e-9){const g1=q3/Math.pow(q2,1.5),g2=q4/(q2*q2)-3,G1=g1*Math.sqrt(ni*(ni-1))/(ni-2),G2=((ni+1)*g2+6)*(ni-1)/((ni-2)*(ni-3));bc=(G1*G1+1)/(G2+3*(ni-1)*(ni-1)/((ni-2)*(ni-3)))}
  const B=20,h=new Float64Array(B);for(const c of ins)h[cl(Math.floor(c/5),0,B-1)]++;
  const K=[1,2,3,2,1],sm=new Float64Array(B);for(let i=0;i<B;i++){let t=0;for(let k=-2;k<=2;k++)t+=K[k+2]*h[cl(i+k,0,B-1)];sm[i]=t/9}
  let best=Infinity,cum=0;const below=[];for(let i=0;i<B;i++){below.push(cum);cum+=h[i]}
  for(let j=1;j<B-1;j++){let pL=0,pR=0;for(let i=0;i<j;i++)pL=Math.max(pL,sm[i]);for(let i=j+1;i<B;i++)pR=Math.max(pR,sm[i]);
   const mL=below[j]+h[j]/2,mR=ni-below[j]-h[j]/2,lo=Math.min(pL,pR);if(mL<.1*ni||mR<.1*ni||lo<=0)continue;best=Math.min(best,sm[j]/lo)}
  vr=best===Infinity?1:Math.min(1,best);
 }
 const v=vr<=.5,b=bc>5/9;
 return{n,m,sd:Math.sqrt(m2),pL:nl/n,pM:(n-nl-nd)/n,pD:nd/n,e0:n0/n,e1:n1/n,bc,vr,bim:ni<50?NaN:v?(b?1:.5):0};
}
function pick(arr,ws,tot){let r=rng()*tot;for(let i=0;i<arr.length;i++){r-=ws[i];if(r<=0)return arr[i]}return arr[arr.length-1]}
function newPred(){const BD=bounds(),x=rnd(BD.x0,BD.x1),y=rnd(BD.y0,BD.y1);return{x,y,hx:x,hy:y,a:rnd(0,6.28),cd:1,kills:0,s:P.ps0,sp:P.pv0}}
function record(){
 const Ls=[],Rs=[];for(const b of bugs)(sideOf(b)?Rs:Ls).push(b);
 const prev=hist[hist.length-1];
 let mm=0;for(const b of bugs)mm+=Math.abs(b.c-bgAt(b.x));mm=bugs.length?mm/bugs.length:NaN;const gv=geneVar();
 const cs=Float32Array.from(bugs,b=>b.c),st=colorStats(cs);
 const bm=new Float32Array(NBX),bn=new Uint16Array(NBX);for(const b of bugs){const j=cl((b.x/(W/NBX))|0,0,NBX-1);bm[j]+=b.c;bn[j]++}for(let j=0;j<NBX;j++)bm[j]=bn[j]?bm[j]/bn[j]:NaN;
 snaps.push({x:Float32Array.from(bugs,b=>b.x),c:cs,bm,bn});if(snaps.length>3000)snaps[snaps.length-3001]=null;
 /* 世代標示：sel、nomate、RI、rin、RIs、risn、pred、starve、heat、sick、pborn、pdied 是上一代（第 gen−1 代）發生的事，
    因為 record() 在 gen++ 之後才執行；其他欄位是第 gen 代開始時（新生個體）的普查。網頁與 CSV 標示為「上一代」，數據本身不移動。 */
 hist.push({gen,wall:P.wall?1:0,mm,gA:gv.gA,gW:gv.gW,sel:cnt.sel,nomate:lastNoMate,n:bugs.length,nL:Ls.length,nR:Rs.length,c:st.m,cL:mean(Ls,'c'),cR:mean(Rs,'c'),bgL:bgEff(0),bgR:bgEff(1),v:mean(bugs,'v'),z:mean(bugs,'z'),zo:zopt(),r:mean(bugs,'r'),o:mean(bugs,'o'),k:mean(bugs,'k'),sdc:st.sd,pL:st.pL,pM:st.pM,pD:st.pD,e0:st.e0,e1:st.e1,bc:st.bc,vr:st.vr,bim:st.bim,Q:eta2(Ls,Rs,'c'),RI:lastRI,rin:lastRIn,RIs:lastRIs,risn:lastRIsn,pred:cnt.pred,starve:cnt.starve,heat:cnt.heat,sick:cnt.sick,T:Tnow(),np:preds.length,ps:mean(preds,'s'),psp:mean(preds,'sp'),pborn:cnt.pborn,pdied:cnt.pdied});
 /* 區域滅絕：上一代這一區還有蟲、這一代沒有（整個族群滅絕時由滅絕報告處理） */
 if(prev&&bugs.length)for(const sd of [0,1]){const nm=sd?'右區':'左區',pn=sd?prev.nR:prev.nL,nn=sd?Rs.length:Ls.length;
  if(pn>0&&nn===0){regExt.push({gen,side:sd,n0:pn,dd:{...cntS[sd]},surv:lastSurvS[sd]});evlog.push({gen,name:nm+'族群消失',auto:1})}
  else if(pn===0&&nn>0){regExt.push({gen,side:sd,back:1,n:nn});evlog.push({gen,name:nm+'重新出現蟲',auto:1})}}
}
function newGen(){
 tm=0;const BD=bounds();foods=[];grid=Array.from({length:COLS*ROWS},()=>[]);
 const nF=Math.round(P.K*FK*rainF()*(1-P.pol/200)*P.hab/100);
 for(let i=0;i<nF;i++){const f={x:rnd(BD.x0+4,BD.x1-4),y:rnd(BD.y0+4,BD.y1-4),dead:false};foods.push(f);grid[((f.y/CELL)|0)*COLS+((f.x/CELL)|0)].push(f)}
 for(const k in cnt)cnt[k]=0;for(const s of cntS)for(const k of CK)s[k]=0;
}
function setup(){
 if(P.seed>0)setSeed(P.seed);else rng=Math.random;
 bugs=[];const BD=bounds();
 for(let i=0;i<P.n;i++)bugs.push(founder(rnd(BD.x0,BD.x1),rnd(BD.y0,BD.y1)));
 preds=[];
 for(let i=0;i<P.pred;i++){const p=newPred();if(P.predOn){p.s=cl(P.ps0+gauss()*.08,.4,2.5);p.sp=cl(P.pv0+gauss()*.08,.5,1.8)}preds.push(p)}
 hist=[];snaps=[];evlog=[];predExt=[];regExt=[];extinct=null;pRound=null;lastVis=NaN;visS=visN=0;gen=1;dead=false;epi=false;lastRI=NaN;lastRIn=lastRIsn=!P.sexual?1:P.wall?2:6;lastRIs=NaN;lastNoMate=0;lastSurvS=[0,0];newGen();record();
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
   if(rng()<cl(p.sp/(.6+.4*tg.v),.2,1)){tg.alive=false;cnt.pred++;cntS[tg.x<MIDX?0:1].pred++;p.kills++;p.cd=1.5+.4*p.kills}else p.cd=.4;
  }
 }
 tm+=dt;if(tm>=GEN)breed();
}
/* 天敵：吃得夠就存活並可能生下小天敵（無性生殖）。小天敵的視力、速度＝親代 ± N(0, 天敵突變幅度)，與蟲的突變設定互相獨立。 */
function predRound(){
 if(!P.predOn)return;
 const pm=P.pmut,next=[],n0=preds.length;let kills=0,need=0;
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
/* 指定存活率選汰（簡稱「指定選汰」；只針對體色 c，0 淺–100 深）：由使用者直接指定不同體色的存活率，用來模擬三種天擇類型，不是人工育種（人擇）。
   傳回「通過這一關的存活機率」，S＝強度（0–1），ω＝20。
   0 關閉：1
   1 方向性：偏深色 w＝1−S(1−c/100)；偏淺色 w＝1−S·c/100。存活率隨體色往有利方向單調增加；不使用目標值。
   2 穩定性：w＝1−S[1−exp(−(c−θ)²/(2ω²))]，越接近目標值 θ 越容易存活。
   3 分裂性：w＝1−S·exp(−(c−θ)²/(2ω²))，越接近 θ 越不利、越往兩端越有利。
   S＝0 時任何模式都不造成額外淘汰。 */
function selFit(c){const S=P.selStr/100;
 if(P.selMode===1)return P.selDir>=0?1-S*(1-c/100):1-S*(c/100);
 const d=c-P.selOpt,gs=Math.exp(-d*d/(2*OMEGA*OMEGA));
 if(P.selMode===2)return 1-S*(1-gs);
 if(P.selMode===3)return 1-S*gs;
 return 1}
function breed(){
 lastVis=visN?visS/visN:NaN;visS=visN=0;
 let nAlive=0;for(const b of bugs)if(b.alive)nAlive++;
 const zo=zopt(),n0=bugs.length,surv=[],nFood=foods.length,dc={pred:cnt.pred,starve:0,heat:0,sick:0,sel:0};
 /* 疾病：族群密度＝本代沒被天敵吃掉、仍存活的個體數 ÷ 環境負載力。在所有繁殖前死亡判定之前算一次，不受判定順序影響。
    死亡機率＝min(0.9, 疾病強度/100 ×(1−抗病力)×(0.5＋0.5×密度))；「疾病爆發」事件＝這一代疾病強度暫時 +50，用同一公式。 */
 const dens=nAlive/P.K,dEff=P.dis+(epi?50:0);
 for(const b of bugs){
  if(!b.alive)continue;
  const sd=b.x<MIDX?0:1;
  const need=(.4+.6*b.z*b.v*b.v)*(1+.3*b.r);
  if(rng()>=b.eat/need){cnt.starve++;dc.starve++;cntS[sd].starve++;continue}
  if(rng()<Math.min(.85,1.2*Math.max(0,Math.abs(b.z-zo)-.15))){cnt.heat++;dc.heat++;cntS[sd].heat++;continue}
  const dp=Math.min(.9,dEff/100*(1-b.r)*(.5+.5*dens));
  if(rng()<dp){cnt.sick++;dc.sick++;cntS[sd].sick++;continue}
  if(P.selMode&&rng()>=selFit(b.c)){cnt.sel++;dc.sel++;cntS[sd].sel++;continue}
  b.w=1+Math.min(2,Math.max(0,b.eat-need)*.4);
  surv.push(b);
 }
 epi=false;
 lastSurvS=[0,0];for(const b of surv)lastSurvS[b.x<MIDX?0:1]++;
 /* 突變率（每個等位基因每代發生突變的機率）；污染會提高突變率是本模擬的假設。突變幅度不受影響。 */
 const mr=cl(P.mutR/100*(1+P.pol/50),0,.5),ms=P.mutS,BD=bounds();
 let wsum=0;for(const b of surv)wsum+=b.w;
 const N=Math.min(Math.round(P.K*1.5),Math.round(wsum*P.f));
 const kids=[];let nEv=0,cross=0,fL=0,mL=0,noMate=0,eSp=0;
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
   /* 配偶選擇：雄蟲權重＝基本權重（存活時吃得好不好 × 性擇偏好的鮮豔度）
      × 體色相似度 exp(−½((體色差)/(40/挑剔度))²) × 二維距離 exp(−(Δx²+Δy²)/150²)。
      只考慮 3×150＝450 px 內的雄蟲；範圍內沒有雄蟲（或屏障開啟時同側沒有）就跳過這次繁殖，不會隨便抓遠處的雄蟲。 */
   const R2=MATE_R*MATE_R,cut=9*R2;
   for(let i=0;i<N;i++){
    const mo=pick(Fm,fws,ft),sig=mo.k>.05?40/mo.k:1e9,ml=mo.x<MIDX;
    let tot=0,tsp=0,csp=0;
    const ws=Ml.map((d,j)=>{
     if(P.wall&&(d.x<MIDX)!==ml)return 0;
     const dd=(d.x-mo.x)**2+(d.y-mo.y)**2;if(dd>cut)return 0;
     const w0=base[j]*Math.exp(-dd/R2);tsp+=w0;if((d.x<MIDX)!==ml)csp+=w0;
     const dc=(d.c-mo.c)/sig,w=w0*Math.exp(-.5*dc*dc);tot+=w;return w;
    });
    if(!(tot>1e-12)){noMate++;continue}
    const fa=pick(Ml,ws,tot),fl=fa.x<MIDX;
    nEv++;if(ml)fL++;if(fl)mL++;if(ml!==fl)cross++;eSp+=csp/tsp;
    const g=gamete(mo,fa);mutate(g,mr,ms);
    const kid=mk(g,0,0);place(kid,mo);kids.push(kid);
   }
  }
 }else if(surv.length&&N>0){
  const ws=surv.map(b=>b.w);let tot=0;for(const x of ws)tot+=x;
  for(let i=0;i<N;i++){
   const p=pick(surv,ws,tot);
   const g=Float32Array.from(p.g);mutate(g,mr,ms);
   const kid=mk(g,0,0);place(kid,p);kids.push(kid);
  }
 }
 /* 跨區交配減少指數：只用這一代「成功交配」的配對。雌、雄各自依交配當時所在位置分左右：
    預期跨區比例 E＝P(雌左)P(雄右)+P(雌右)P(雄左)，實際比例 O＝跨區配對數／配對數，指數＝1−O/E（可小於 0）。
    NA 代碼：1 無性生殖、2 屏障開啟、3 成功交配不足 30 對、4 某一區參與交配的雌或雄少於 5、5 預期跨區比例 < 0.05、6 還沒有上一代的交配（第 1 代）。這些值在 record() 記到下一代那一列。
    注意：蟲只和附近的蟲交配，左右區又很大，所以就算完全沒有擇偶偏好，跨區交配本來就很少，這個指數會接近 1。
    因此另外計算「扣除距離後的跨區交配減少」RIs：每一次成功交配，用同樣的距離與基本權重、但「不考慮體色偏好」，
    算出這隻雌蟲選到另一區雄蟲的機率 q，取平均得到 Es；RIs＝1−O/Es。沒有擇偶偏好時 RIs 約為 0；偏好讓跨區交配變少時 RIs 變大。
    RIs 另外的 NA 代碼：7 依距離預期的跨區交配比例 Es < 0.02（交配太局部，無法評估）。 */
 lastNoMate=noMate;
 if(!P.sexual){lastRI=NaN;lastRIn=1}
 else if(P.wall){lastRI=NaN;lastRIn=2}
 else if(nEv<30){lastRI=NaN;lastRIn=3}
 else if(fL<5||nEv-fL<5||mL<5||nEv-mL<5){lastRI=NaN;lastRIn=4}
 else{const pF=fL/nEv,pM=mL/nEv,E=pF*(1-pM)+(1-pF)*pM;if(E<.05){lastRI=NaN;lastRIn=5}else{lastRI=1-(cross/nEv)/E;lastRIn=0}}
 if(lastRIn===0||lastRIn===5){const Es=eSp/nEv;if(Es<.02){lastRIs=NaN;lastRIsn=7}else{lastRIs=1-(cross/nEv)/Es;lastRIsn=0}}else{lastRIs=NaN;lastRIsn=lastRIn}
 if(P.wall&&P.mig>0)for(const kd of kids)if(rng()<P.mig/100){kd.x=kd.x<MIDX?rnd(MIDX+5,BD.x1):rnd(BD.x0,MIDX-5);kd.hx=kd.x;kd.hy=kd.y}
 for(let i=0;i<P.imm;i++)kids.push(founder(rnd(BD.x0,BD.x1),rnd(BD.y0,BD.y1)));
 const nFm=surv.filter(b=>b.sex===0).length,nMl=surv.length-nFm;
 if(kids.length===0)extinct=extReport({gen,n0,surv:surv.length,nFm,nMl,N,dc,nFood,np:preds.length,T:Tnow(),zo,noMate});
 predRound();
 bugs=kids;gen++;dead=bugs.length===0;
 if(dead)evlog.push({gen:gen-1,name:'蟲族群滅絕',auto:1});
 record();
 if(hooks.gen)hooks.gen(gen);
 newGen();
}
/* 蟲族群滅絕報告：最後一代發生了什麼，以及最近幾代的趨勢 */
function extReport(r){
 const CN={pred:'被天敵吃掉',starve:'餓死',heat:'溫度不適',sick:'疾病',sel:'指定選汰'};
 const ds=Object.entries(r.dc).filter(e=>e[1]>0).sort((a,b)=>b[1]-a[1]);
 let direct;
 if(r.surv===0)direct=`第 ${r.gen} 代的 ${r.n0} 隻蟲全部在繁殖前死亡`;
 else if(P.sexual&&(r.nFm===0||r.nMl===0))direct=`第 ${r.gen} 代只剩 ${r.surv} 隻存活，而且全是${r.nFm?'雌':'雄'}性，找不到配偶，無法繁殖`;
 else if(P.sexual&&r.noMate>0)direct=P.wall?`第 ${r.gen} 代剩 ${r.surv} 隻存活，但屏障兩側都找不到同側的異性配偶，無法繁殖`:`第 ${r.gen} 代剩 ${r.surv} 隻存活，但彼此距離太遠，雌蟲附近（${3*MATE_R} px 內）都找不到雄蟲，無法繁殖`;
 else direct=`第 ${r.gen} 代剩 ${r.surv} 隻存活，但營養太差，生不出後代`;
 const recent=hist.slice(-6),trend=recent.map(h=>h.n);
 const sum={pred:0,starve:0,heat:0,sick:0,sel:0};for(const h of recent)for(const k in sum)sum[k]+=h[k]||0;for(const k in sum)sum[k]+=r.dc[k];
 const tot=Object.values(sum).reduce((a,b)=>a+b,0),main=Object.entries(sum).filter(e=>e[1]>0).sort((a,b)=>b[1]-a[1]);
 const ctx=[];
 const peak=Math.max(r.n0,...trend);
 if(r.nFood<peak*.8)ctx.push(`食物不夠：每代只有 ${r.nFood} 份食物，最近幾代族群最多曾有 ${peak} 隻（降雨、污染、棲地面積、環境負載力都會影響食物量）`);
 if(Math.abs(Tnow()-20)>=6||P.warm)ctx.push(`氣溫 ${Tnow().toFixed(1)}°C，最適體型變成 ${r.zo.toFixed(2)}；體型和最適值差太多的個體容易因溫度死亡`);
 if(r.np>=10)ctx.push(`天敵很多（${r.np} 隻）`);
 if(P.dis>0)ctx.push(`疾病強度 ${P.dis}`);
 if(P.pol>0)ctx.push(`污染 ${P.pol}：背景變深、食物變少、突變率上升（本模擬的假設）`);
 if(P.hab<100)ctx.push(`棲地只剩 ${P.hab}%`);
 if(P.selMode&&P.selStr>0)ctx.push(`指定選汰開啟（強度 ${P.selStr}%）`);
 const evs=evlog.filter(e=>!e.auto&&e.gen>=r.gen-5).map(e=>`第${e.gen}代${e.name}`);if(evs.length)ctx.push('最近發生的事件：'+evs.join('、'));
 return{gen:r.gen,direct,last:ds.map(([k,v])=>`${CN[k]} ${v}`).join('、')||'無',
  main:main.slice(0,3).map(([k,v])=>`${CN[k]}（${Math.round(v/tot*100)}%）`).join('、')||'無',trend,ctx};
}
const EVN={bottleneck:'瓶頸事件（約90%死亡）',epidemic:'疾病爆發（本代疾病強度+50）',predator:'天敵入侵（+4隻）',pollution:'污染爆發（+60）',flip:'背景反轉',heat:'氣溫驟升（+8°C）'};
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
/* 批次實驗（網頁的「天擇比較實驗」與電腦實驗共用）：用指定設定與種子跑 G 代（G 次繁殖），回傳每代摘要與最後的體色分布 */
function runOne(cfg,seed,G,prog){
 Object.assign(P,DEF,cfg);P.seed=seed;hooks.gen=prog||null;setup();
 while(gen<=G&&!dead)step(.1);
 hooks.gen=null;
 const keys=['c','sdc','n','pL','pM','pD','e0','e1','sel','bim','bc','vr'],ser={};for(const k of keys)ser[k]=hist.map(h=>h[k]);
 const last=snaps[snaps.length-1],fh=new Array(20).fill(0);if(last)for(const c of last.c)fh[cl(Math.floor(c/5),0,19)]++;
 return{seed,ext:dead,extGen:dead?gen-1:0,ser,fh,fs:last&&last.c.length?colorStats(last.c):null};
}
