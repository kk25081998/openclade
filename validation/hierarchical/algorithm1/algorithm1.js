// Algorithm 1 of Hopkins & St John (2021) against OpenClade's exact score, for the same groups of characters and random trees as ../compare.js.
// Usage: DATASETS=<TreeSearch>/inst/datasets node algorithm1.js
// Ties for the best labelling are handled in four ways; every one can end above the minimum.
const fs=require('fs'),path=require('path'),O=path.join(__dirname,'..','..','..','src');const E=require(path.join(O,'engine.js')),P=require(path.join(O,'parser.js'));
const INF=1e9;
function alg(b,secs,tree,n,post,rule){ // Algorithm 1 as its proof reads, costs in the engine's units; rule 0: both children present first; 1: a present child first; 2: follow every tie
  const C=b.change,K=secs.length,ALL=secs.map(()=>4095),R=new Map();let capped=false;
  const get=(v)=>{if(v<n){const o=b.only[v],L=secs.map(s=>s.sets[v]||4095);return [[o&1?0:INF,o&2?0:INF,o===1?ALL:L]];}return R.get(v);};
  let last;for(const v of post){const out=new Map();for(const [a1,p1,L1] of get(tree.left[v]))for(const [a2,p2,L2] of get(tree.right[v])){
    const a=Math.min(a1+a2,a1+p2+C,p1+a2+C,p1+p2+2*C);let miss=0;const F=L1.map((x,j)=>{const i=x&L2[j];if(i)return i;miss+=secs[j].w;return x|L2[j];});
    const o=[[p1+p2+miss,F],[a1+p2+C,L2],[p1+a2+C,L1],[a1+a2+2*C,ALL]];const p=Math.min(o[0][0],o[1][0],o[2][0],o[3][0]);
    const put=(L)=>{if(out.size>=400){capped=true;return;}out.set(a+'|'+p+'|'+L.join(),[Math.min(a,INF),Math.min(p,INF),L]);};
    if(rule===3){const U=secs.map(()=>0);for(const q of o)if(q[0]===p)q[1].forEach((x,j)=>U[j]|=x);put(U);}else if(rule===2){for(const q of o)if(q[0]===p)put(q[1]);}else for(const k of rule?[1,2,0,3]:[0,1,2,3])if(o[k][0]===p){put(o[k][1]);break;}}
    last=[...out.values()];R.set(v,last);}
  return [Math.min(...last.map(x=>Math.min(x[0],x[1]))),capped];}
const names=['both children present first (as in the authors\' code)','a present child first (line 8 as printed)','luckiest ties','every tied label kept as one indeterminate label'];
function tally(){return names.map(()=>({n:0,up:0,down:0,sum:0,max:0,cap:0,mats:new Set(),trees:new Map()}));}
function group(h,d,b,alpha){if(h.blocks.some(x=>x.c===b.c&&x.deps.some(c=>h.blocks.some(y=>y.c===c))))return null;const forms=b.secs.some(q=>d.colChar[q.j]===b.c),secs=b.secs.filter(q=>d.colChar[q.j]!==b.c),w=b.change*alpha/secs.length;
  if(!secs.length||(forms&&Math.abs(w-Math.round(w))>1e-9))return null;return Object.assign({},b,{secs:forms?secs.map(q=>Object.assign({},q,{w:Math.round(w)})):secs});}
function add(T,b,tr,n,m,key){const post=E.postorder(tr,[]),ex=E.blockCost(b,tr,n,post);for(let r=0;r<4;r++){const [s,cap]=alg(b,b.secs,tr,n,post,r),x=T[r],dd=(s-ex)/b.change;if(process.env.LIST&&r>=2&&Math.abs(dd)>1e-6)console.log('   ',r===3?'indeterminate':'every tie',m,key.replace(m,'tree/alpha '),'controlling character',b.c+1,'dependents',b.secs.length,'difference',dd.toFixed(3));x.n++;if(cap)x.cap++;x.trees.set(key,(x.trees.get(key)||0)+dd);if(dd>1e-6){x.up++;x.sum+=dd;x.max=Math.max(x.max,dd);x.mats.add(m);}else if(dd<-1e-6)x.down++;}}
function show(title,T){console.log(title);T.forEach((x,i)=>{const v=[...x.trees.values()];console.log(`  ${names[i]}: ${x.up} of ${x.n} group scores above the minimum (${(100*x.up/x.n).toFixed(2)}%), below ${x.down}, mean excess ${x.up?(x.sum/x.up).toFixed(2):0}, max ${x.max.toFixed(2)}, matrices ${x.mats.size}; whole trees above ${v.filter(q=>q>1e-6).length} of ${v.length}${x.cap?`; ties cut short in ${x.cap}`:''}`);});}
// 1. the random trees of validation/hierarchical/compare.js (31 matrices)
{const D=process.env.DATASETS,rng=new E.RNG(77),T=tally();for(const f of fs.readdirSync(D).filter(x=>x.endsWith('.nex'))){const mx=P.parseMatrix(fs.readFileSync(path.join(D,f),'utf8')),h=P.findHierarchy(mx,0.9),n=mx.taxa.length;
  const trees=Array.from({length:20},()=>E.rootOn(E.randomTree(n,rng),0));for(const alpha of [1,0.5]){const d=E.encode(mx,'hierarchical',{hierarchy:h.blocks,alpha});for(const b0 of d.hs.blocks){const b=group(h,d,b0,alpha);if(b)trees.forEach((t,i)=>add(T,b,t,n,f,f+i+alpha));}}}show('Random trees, 31 matrices, alpha 1 and 0.5',T);}
