/* 確認網頁介面「只改文字」（V2.2.2 新增）。
   用法：node tests/text_only.js <舊版 evo.src.html> [新版，預設 src/evo.src.html]（需要 acorn：npm i acorn）
   1. 程式部分：把兩版 <script> 內的程式切成語法單位（token），字串與樣板字串的文字部分換成同一個記號後，兩版必須完全相同。
      也就是：變數、函式、運算、數字（包含所有設定的範圍與預設值）、呼叫順序都沒有改，只有引號裡的文字不同。
   2. HTML 部分：列出兩版標籤（含屬性）的差異；只改文字時，差異只會是新增或刪除的說明段落標籤。 */
const fs=require('fs'),path=require('path');
let acorn;try{acorn=require('acorn')}catch(e){console.log('需要 acorn（npm i acorn）');process.exit(2)}
const oldF=process.argv[2],newF=process.argv[3]||path.join(__dirname,'../src/evo.src.html');
if(!oldF){console.log('用法：node tests/text_only.js <舊版 evo.src.html> [新版]');process.exit(2)}
let fail=0;const ok=(c,m)=>{console.log((c?'通過':'失敗')+'  '+m);if(!c)fail++};
const read=f=>fs.readFileSync(f,'utf8');
const scripts=s=>[...s.matchAll(/<script>([\s\S]*?)<\/script>/g)].map(m=>m[1]);
const html=s=>s.replace(/<script>[\s\S]*?<\/script>/g,'<script></script>').replace(/<style>[\s\S]*?<\/style>/g,'<style></style>');
function toks(code){const out=[],txt=[];
 for(const t of acorn.tokenizer(code,{ecmaVersion:'latest',sourceType:'script'})){
  const lab=t.type.label;
  if(lab==='string'||lab==='template'){out.push(lab+':<文字>');txt.push(String(t.value))}
  else out.push(lab+':'+(t.value===undefined?'':String(t.value)));
 }return{out,txt}}
const O=read(oldF),N=read(newF);
/* 1. 程式 */
const so=scripts(O),sn=scripts(N);
ok(so.length===sn.length,`<script> 區塊數相同（${so.length}／${sn.length}）`);
let same=true,changed=0,total=0,nt=0;
for(let i=0;i<Math.min(so.length,sn.length);i++){const a=toks(so[i]),b=toks(sn[i]);nt+=b.out.length;
 if(a.out.length!==b.out.length||a.out.some((x,j)=>x!==b.out[j])){same=false;
  const j=a.out.findIndex((x,k)=>x!==b.out[k]);console.log(`      第 ${i+1} 個 <script> 第 ${j} 個 token 不同：`,a.out.slice(j,j+5),'→',b.out.slice(j,j+5))}
 total+=b.txt.length;for(let k=0;k<Math.min(a.txt.length,b.txt.length);k++)if(a.txt[k]!==b.txt[k])changed++;}
ok(same,`程式碼 ${nt} 個語法單位中，除了字串文字以外完全相同（共 ${total} 個字串，其中 ${changed} 個文字改變）`);
/* 2. HTML 標籤 */
const tags=s=>[...html(s).matchAll(/<\/?[a-zA-Z][^>]*>/g)].map(m=>m[0]);
const A=tags(O),B=tags(N);
const dp=Array.from({length:A.length+1},()=>new Int32Array(B.length+1));
for(let i=A.length-1;i>=0;i--)for(let j=B.length-1;j>=0;j--)dp[i][j]=A[i]===B[j]?dp[i+1][j+1]+1:Math.max(dp[i+1][j],dp[i][j+1]);
const add=[],del=[];let i=0,j=0;
while(i<A.length&&j<B.length){if(A[i]===B[j]){i++;j++}else if(dp[i+1][j]>=dp[i][j+1])del.push(A[i++]);else add.push(B[j++])}
while(i<A.length)del.push(A[i++]);while(j<B.length)add.push(B[j++]);
const onlyText=[...add,...del].every(t=>/^<\/?(li|b|p|small|br)>$/.test(t));
ok(onlyText,`HTML 標籤 ${B.length} 個：新增 ${add.length} 個、刪除 ${del.length} 個${add.length+del.length?'（'+[...add.map(t=>'+'+t),...del.map(t=>'−'+t)].join(' ')+'）':''}，都只是文字段落的標籤，沒有改動任何控制項或屬性`);
console.log(fail?`共 ${fail} 項失敗`:'全部通過');process.exit(fail?1:0);
