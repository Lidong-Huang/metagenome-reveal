/* Small, offline teaching datasets. All calculations use unrounded input values. */
(() => {
"use strict";
const $ = (sel, root=document) => root.querySelector(sel);
const data = JSON.parse($("#workbook-data").textContent);
const originals = structuredClone(data);
const source={qc:"原 PPT 第 4 页 · clean_reads 表",asm:"原 PPT 第 5 页 · Contigs 表",orfReport:"原 PPT 第 6 页 · ORF 与目录"};
const samples=["A1","A2","A3","B1","B2","B3"];
const labs=[], byKey=new Map(), tails=new Map();
const sum=a=>a.reduce((s,v)=>s+v,0), mean=a=>sum(a)/a.length, sq=x=>x*x, dot=(a,b)=>sum(a.map((x,i)=>x*b[i]));
const center=a=>a.map(x=>x-mean(a)), ss=a=>dot(a,a), sd=a=>Math.sqrt(ss(center(a))/(a.length-1));
const f=(x,d=2)=>Number.isFinite(x)?(+x.toFixed(d)).toLocaleString("en-US",{maximumFractionDigits:d,useGrouping:false}):"无定义";
const seq=(a,p=2)=>a.map(v=>f(v,p)).join("、"), pct=(x,d=2)=>f(100*x,d)+"%";
const count=(a,fn)=>a.filter(fn).length, transpose=a=>a[0].map((_,i)=>a.map(r=>r[i]));
const col=(a,i)=>a.map(r=>r[i]), part=(a,c=1)=>a.map(r=>r.slice(c)), dist=(a,b)=>Math.sqrt(sum(a.map((x,i)=>sq(x-b[i]))));
const nz=x=>{check(x>0,"分母须大于 0，请检查输入表。");return x;};
const check=(ok,msg)=>{if(!ok) throw new RangeError(msg);};
const rate=a=>a.map(v=>v/nz(sum(a))), ab=a=>transpose(part(a)).map(rate);
const bray=(a,b)=>sum(a.map((x,i)=>Math.abs(x-b[i])))/nz(sum(a)+sum(b));
const pairs=a=>a.flatMap((_,i)=>a.slice(i+1).map((_,k)=>[i,i+1+k]));
const rank=a=>a.map(x=>1+count(a,v=>v<x-1e-10)+(count(a,v=>Math.abs(v-x)<1e-10)-1)/2);
const cor=(a,b)=>dot(center(a),center(b))/Math.sqrt(ss(center(a))*ss(center(b)));
const sp=(a,b)=>cor(rank(a),rank(b));
const combos=(n,k,i=0)=>k===0?[[]]:i>n-k?[]:combos(n,k-1,i+1).map(s=>[i,...s]).concat(combos(n,k,i+1));
const perms=a=>a.length===0?[[]]:a.flatMap((x,i)=>perms(a.filter((_,j)=>j!==i)).map(s=>[x,...s]));
const exact=(a,b)=>{const x=rank(a),y=rank(b),r=cor(x,y); if(!Number.isFinite(r))return [NaN,NaN,0,0];
  const all=perms(y),k=count(all,v=>Math.abs(cor(x,v))>=Math.abs(r)-1e-10);return [r,k/all.length,k,all.length];};
const bh=p=>{const ids=p.map((_,i)=>i).sort((i,j)=>p[i]-p[j]),out=[];let last=1;
 for(let k=p.length-1;k>=0;k--){const i=ids[k];last=Math.min(last,p[i]*p.length/(k+1));out[i]=last;}return out;};
function split(a,ids){return [a.filter((_,i)=>ids.includes(i)),a.filter((_,i)=>!ids.includes(i))];}
function ucalc(x){
 const n=x.length,m=n/2,r=rank(x),u=sum(r.slice(0,m))-m*(m+1)/2,all=combos(n,m);
 const k=count(all,ids=>Math.abs(sum(ids.map(i=>r[i]))-m*(n+1)/2)>=Math.abs(u-m*m/2)-1e-9);
 return {r,u,k,p:k/all.length,t:all.length};
}
function distances(x){return x.map(a=>x.map(b=>bray(a,b)));}
function groupStats(x) {
 const D=distances(x),ij=pairs(x),ds=ij.map(([i,j])=>D[i][j]),r=rank(ds),n=x.length,m=n/2;
 const res=combos(n,m).map(ids=>{
  const same=([i,j])=>ids.includes(i)===ids.includes(j);
  const w=mean(r.filter((_,k)=>same(ij[k]))),b=mean(r.filter((_,k)=>!same(ij[k]))),R=(b-w)*4/(n*(n-1));
  const T=ss(ds)/n,W=ss(ds.filter((_,k)=>same(ij[k])))/m,B=T-W,F=W===0?(T>0?Infinity:NaN):B*(n-2)/W;
  return {ids,w,b,R,T,W,B,F};
 });
 const z=res[0];return {...z,ij,ds,r,D,res,k:count(res,v=>v.R>=z.R-1e-9),kF:count(res,v=>v.F>=z.F-1e-9)};
}
function pca(points,fromDistance=false) {
 const n=points.length;
 const mat=fromDistance?points.map(r=>r.map(sq)):transpose(transpose(points).map(center));
 const avg=mean(mat.flat());
 const B=mat.map((r,i)=>mat.map((s,j)=>fromDistance?-.5*(r[j]-mean(r)-mean(s)+avg):dot(r,s)));
 const V=B.map((r,i)=>r.map((_,j)=>+(i===j))),M=B.map(r=>r.slice());
 // Jacobi rotations diagonalize a real symmetric matrix.
 for(let t=0;t<160;t++){
   let p=0,q=1;for(const [i,j] of pairs(M))if(Math.abs(M[i][j])>Math.abs(M[p][q])){p=i;q=j;}
   if(Math.abs(M[p][q])<1e-13)break;
   const th=.5*Math.atan2(2*M[p][q],M[q][q]-M[p][p]),c=Math.cos(th),s=Math.sin(th);
   const rotate=a=>{const u=a[p],v=a[q];a[p]=c*u-s*v;a[q]=s*u+c*v;};
   M.forEach(rotate); V.forEach(rotate);
   for(let k=0;k<n;k++){const a=[M[p][k],M[q][k]];M[p][k]=c*a[0]-s*a[1];M[q][k]=s*a[0]+c*a[1];}
 }
 const eig=V.map((_,i)=>({l:M[i][i],v:col(V,i)})).sort((a,b)=>b.l-a.l);
 const pos=sum(eig.map(e=>Math.max(0,e.l)));check(pos>1e-12,"所有样本相同，没有可展示的变异。");
 return {B,mat,eig,pos,xy:V.map((_,i)=>eig.slice(0,2).map(e=>Math.sqrt(Math.max(0,e.l))*e.v[i]))};
}
const esc=s=>String(s).replace(/[&<>"']/g,ch=>({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&#39;"}[ch]));
const tab=(name,h,rows)=>({name,h,rows});
const matrix=(name,h,m,d=3)=>tab(name,["样本",...h],m.map((r,i)=>[h[i],...r.map(v=>f(v,d))]));
const view=(steps,reading,tabs=[],graph="")=>({steps,reading,tabs,graph});
const bars=(names,v,labels=v.map(x=>f(x)),max=Math.max(...v,1e-12))=>'<div class="wb-bars">'+v.map((x,i)=>'<div><b>'+esc(names[i])+'</b><i><span style="width:'+Math.min(Math.max(0,x/max*100),100)+'%"></span></i><strong>'+esc(labels[i])+'</strong></div>').join("")+'</div>';
const stack=(names,v)=>'<div class="wb-stack">'+v.map((x,i)=>'<div><b>'+names[i]+'</b><i>'+x.map((p,j)=>'<span title="'+pct(p)+'" style="width:'+100*p+'%;--c:'+["#176f72","#eca848","#b65448","#6388bb","#976f9f","#9fa698"][j]+'">'+(p>.12?pct(p,0):"")+'</span>').join("")+'</i></div>').join("")+'</div>';
function trend(depths,series,names){
 const palette=["#086f70","#b44932","#574597"];
 const xmax=Math.max(...depths),ymax=Math.max(1,Math.ceil(Math.max(...series.flat())));
 const X=x=>47+470*x/xmax,Y=y=>122-103*y/ymax;
 let svg='<svg viewBox="0 0 675 158" class="wb-trend" role="img" aria-label="'+esc(names.join("、"))+' 随样本量或抽样量的变化">';
 for(const v of [0,ymax/2,ymax]){
  svg+='<text x="40" y="'+(Y(v)+5)+'" text-anchor="end">'+f(v,1)+'</text><path stroke="#c4d1c9" d="M47 '+Y(v)+'H518"/>';
 }
 svg+='<path fill="none" stroke="#597774" d="M47 14V122H522"/>';
 let prev=0;
 depths.forEach((x,i)=>{
  if((X(x)-prev>35 && X(xmax)-X(x)>38)||i===depths.length-1){
   svg+='<text x="'+X(x)+'" y="147" text-anchor="middle">'+x+'</text>';prev=X(x);
  }
 });
 series.forEach((r,i)=>{
  const c=palette[i],pts=r.map((y,j)=>[X(depths[j]),Y(y)]),n=names[i];
  svg+='<polyline fill="none" pathLength="1" points="'+pts.map(p=>p.join(",")).join(" ")+'" stroke="'+c+'" stroke-width="3.5" stroke-linejoin="round"/>';
  pts.forEach(([x,y],j)=>{svg+='<circle cx="'+x+'" cy="'+y+'" r="4" fill="'+c+'"><title>'+esc(n)+' · '+depths[j]+' → '+f(r[j],4)+'</title></circle>';});
  svg+='<text x="550" y="'+(34+32*i)+'" fill="'+c+'">● '+esc(n)+'</text>';
 });
 return svg+"</svg>";
}
function scatter(xy) {
 const a=col(xy,0),b=col(xy,1),range=u=>Math.max(...u)-Math.min(...u);
 const scale=Math.min(540/(range(a)||1e-8),116/(range(b)||1e-8));
 const pt=(x,y)=>[315+(x-mean([Math.max(...a),Math.min(...a)]))*scale,80-(y-mean([Math.max(...b),Math.min(...b)]))*scale];
 const [x0,y0]=pt(0,0);
 return '<svg class="wb-scatter" viewBox="0 0 650 164" role="img" aria-label="样本排序坐标图，横轴第一轴，纵轴第二轴"><path d="M12 '+y0+'H630 M'+x0+' 6V154" stroke="#a3b6b3" stroke-dasharray="6 4"/>'+xy.map(([x,y],i)=>{const [u,v]=pt(x,y);return '<circle cx="'+u+'" cy="'+v+'" r="6" fill="'+(i<3?"#00736a":"#b14c30")+'"/><text x="'+(u+(i%2?8:-8))+'" y="'+(v+(i%2?17:-8))+'" text-anchor="'+(i%2?'start':'end')+'">'+samples[i]+'</text>';}).join("")+'</svg>';
}
function lab(anchor,id,title,key,goal,compute){
 const el=document.getElementById(anchor),s=document.createElement("section");
 const no=labs.length+1, label="演算 "+String(no).padStart(2,"0");
 s.className="wb-page "+[...el.classList].find(c=>c.startsWith("theme-"));
 s.id="calc-"+id;s.dataset.part=el.dataset.part;s.dataset.nav=label+" · "+title;s.setAttribute("aria-label",title);
 const origin=source[key]||"模拟数据";
 s.innerHTML='<header class="slide-head"><div class="kicker">'+s.dataset.part+'　/　'+label+'</div><h2>'+title+'</h2></header><p class="wb-goal">'+goal+'</p>'+
 '<div class="wb-layout"><div class="wb-book"><div class="wb-top"><strong>'+origin+'</strong><div><button data-op="csv">导出 CSV</button><button data-op="reset">还原</button></div></div><div class="wb-tabs"></div><div class="wb-fx"><b></b><i>ƒx</i><span></span></div><div class="wb-surface"></div><div class="wb-graph"></div></div>'+
 '<div class="wb-walk"><div class="wb-tools"><b>计算过程</b><button data-op="play">播放步骤</button><button data-op="step">下一步</button></div><div class="wb-steps"></div></div></div>'+
 '<div class="wb-answer" aria-live="polite"></div><footer class="folio"><span class="folio-num"></span><button data-jump="'+anchor+'">回看讲解</button><span class="ref"></span><button data-reading="methods">方法参考</button></footer>';
 (tails.get(anchor)||el).after(s);tails.set(anchor,s);
 const obj={s,key,compute,anchor,no,step:-1,idx:0,cell:null};
 labs.push(obj);if(!byKey.has(key))byKey.set(key,[]);byKey.get(key).push(obj);
}

// 01 • Read quality and denominators
lab("s08a-qc-purpose","phred","从一个碱基的 Q 值算出错概率","phred","同一条读段中，哪些位置对预计错误数贡献最大？逐位换算概率，才能比较不同质量的碱基。",a=>{
 const q=col(a,2),p=q.map(x=>10**(-x/10)),i=p.indexOf(Math.max(...p));
 return view([
 ["读懂质量字符","Q = 字符的 ASCII 码 − 33","本例用 Phred+33。字符 I 的编码为 73，所以 Q = 40。"],
 ["把对数换回概率","Q = −10 log₁₀(p)　→　p = 10^(−Q/10)","第 3 位的 Q 为 "+q[2]+"，估计出错率为 "+pct(p[2],5)+"。"],
 ["估计这段序列的错误数","E = Σ pᵢ = "+f(sum(p),5),"把各位的概率相加，得到期望错误个数。它可以是小数。"]
 ],"第 "+(i+1)+" 位的估计错误率最高，为 "+pct(p[i],5)+"。单个碱基的 Q 值和整批数据的 Q30 占比回答不同的问题。",[tab("逐位概率",["位点","碱基","Q","出错概率","累计期望"],a.map(([id,b,x],i)=>[id,b,x,f(p[i],8),f(sum(p.slice(0,i+1)),6)]))]);
});

// 03 • Genes

function gene(a){
 const x=part(a,2),r=x.map((row,i)=>row.map(c=>c*1000/nz(a[i][1]))),t=transpose(r).map(v=>rate(v).map(p=>p*1e6));
 return {x,r,t,table:tab("TPM",["基因",...samples],transpose(t).map((v,i)=>[a[i][0],...v.map(y=>f(y,1))]))};
}
lab("s04-data","tpm","将六个基因的读段数换算为 TPM","genes","从读段表中取出 A1 这一列。要知道 g2 占多大比例，需要把它的长度校正值和同列六个基因的校正值之和相比。",a=>{
 const {x,r,t,table}=gene(a),v=col(r,0),k=1;
 return view([
 ["先看 A1 的 g2","RPK = 读段数 / (长度 bp / 1000)",x[k][0]+" / ("+a[k][1]+" / 1000) = "+f(r[k][0])+"。每个基因按自己的长度换算。"],
 ["只在 A1 这一列求和","S = Σ 本样本所有基因的 RPK",v.map(z=>f(z)).join(" + ")+" ≈ "+f(sum(v))+"。其他样本各有自己的 S。"],
 ["把比例放大到百万分之一","TPM = RPK / S × 10⁶","A1 的 g2 为 "+f(v[k])+" / "+f(sum(v))+" × 10⁶ ≈ "+f(t[0][k])+" TPM。"]
 ],"A1 中 g2 占校正后总量的 "+pct(t[0][k]/1e6)+"。每列 TPM 合计 100 万，表中显示值经过四舍五入。",[tab("RPK",["基因",...samples],r.map((v,i)=>[a[i][0],...v.map(y=>f(y,2))])),table],stack(["A1","B1"],[rate(t[0]),rate(t[3])]));
});
lab("s17a-correlation-formula","pearson","用相同的基因对齐两份样本","genes","把 A1、A2 的各基因 TPM 抄成两列，用 Pearson r 检查两个样本中哪些基因偏高、哪些偏低，变化是否一致。",a=>{
 const {t,table}=gene(a),[x,y]=t.map(v=>v.map(z=>z/10000)),u=center(x),v=center(y),r=cor(x,y);
 check(Number.isFinite(r),"A1 或 A2 没有丰度变化，相关系数无定义。");
 return view([
 ["把 TPM 换成百分数，逐列减均值","uᵢ = xᵢ − x̄　　vᵢ = yᵢ − ȳ","百分数 = TPM / 10000。g1 的两个偏差为 "+f(u[0])+"、"+f(v[0])+" 个百分点。"],
 ["同一个基因的偏差相乘","Sxy = Σ uᵢvᵢ　　Sxx = Σ uᵢ²　　Syy = Σ vᵢ²","乘积和为 "+f(dot(u,v))+"，两列偏差平方和分别为 "+f(ss(u))+" 和 "+f(ss(v))+"。"],
 ["消除两列波动幅度的影响","r = Sxy / √(Sxx × Syy)",f(dot(u,v))+" / √("+f(ss(u))+" × "+f(ss(v))+") ≈ "+f(r,4)+"。"]
 ],"A1 与 A2 的 r 为 "+f(r,4)+"，A1 与 B1 为 "+f(cor(t[0],t[3]),4)+"。这里的 6 对数是 6 个基因，跨样本指标相关则以样本配对。",[table,tab("偏差乘积",["基因","u","v","uv","u²","v²"],u.map((z,i)=>[a[i][0],...[z,v[i],z*v[i],z*z,v[i]*v[i]].map(x=>f(x))])),matrix("相关矩阵",samples,t.map(x=>t.map(y=>cor(x,y))))]);
});

// 04 • Within-sample diversity and between-sample distances
// All three indices use the same simulated species counts, separately from the genus percentages.
const alphaMetrics=[
 {name:"Shannon H′",symbol:"H′",hint:"H′ 综合反映物种丰富度与均匀度。",digits:3,
  value:c=>-sum(rate(c).map(p=>p>0?p*Math.log(p):0))},
 {name:"Simpson D",symbol:"D",hint:"D 越大，丰度越集中在少数优势物种上。",digits:4,
  value:c=>ss(rate(c))},
 {name:"Chao1",symbol:"Chao1",hint:"Chao1 用稀有物种的计数估计物种总数。",digits:3,
  value:c=>{
   const S=count(c,n=>n>0),f1=count(c,n=>n===1),f2=count(c,n=>n===2);
   return S+f1*(f1-1)/(2*(f2+1));
  }}
];
let alphaMetric=alphaMetrics[0];
const alphaP=p=>p<.00001?"< 0.00001":"= "+p.toFixed(5);
// Two independent groups, n = 3 each. For F(1,4), the survival function
// follows directly from I_(F/(F+4))(1/2,2), factored to avoid cancellation.
function anova(rows){
 const {name,value}=alphaMetric;
 const v=transpose(part(rows)).map((c,i)=>{
  check(sum(c)>0,samples[i]+" 的计数全为零，无法比较。请检查该列。");
  return value(c);
 });
 const m=[mean(v.slice(0,3)),mean(v.slice(3))],u=mean(v);
 const B=3*sum(m.map(x=>sq(x-u))),e=v.map((z,i)=>sq(z-m[i<3?0:1])),W=sum(e);
 check(W>1e-14,name+" 在两组内均无波动，无法计算普通 F 值。");
 const F=4*B/W,h=Math.sqrt(F/(F+4)),p=sq(1-h)*(1+h/2);
 return {v,m,u,B,W,F,p,raw:tab("样本指标",["样本","组别",name,"组均值","组内残差²"],v.map((z,i)=>[samples[i],samples[i][0],f(z,5),f(m[+(i>=3)],5),f(e[i],7)])),table:tab("方差分析",["来源","平方和","自由度","均方","F","原始 p"],[["组间",f(B,7),1,f(B,7),f(F,5),p<.00001?"< 0.00001":p.toFixed(5)],["组内",f(W,7),4,f(W/4,7),"—","—"],["总计",f(W+B,7),5,"—","—","—"]])};
}
lab("calc-shannon","anova","用 ANOVA 检验 α 多样性的差异","alphaCounts","选择一项 α 多样性指标",a=>{
 const z=anova(a),{B,W,F,p}=z,{name,symbol}=alphaMetric;
 return view([
 ["按组计算 "+name+" 均值","组均值 = 组内 3 份样本的 "+symbol+" 之和 ÷ 3","A 组均值 "+f(z.m[0],5)+"，B 组均值 "+f(z.m[1],5)+"，总均值 "+f(z.u,5)+"。",1],
 ["区分组间差异和组内波动","B = Σ n组(组均−总均)²　W = Σ("+symbol+"−组均)²","组间平方和 B ≈ "+f(B,6)+"，组内平方和 W ≈ "+f(W,6)+"。自由度分别为 2−1 和 6−2。",2],
 ["用两个均方的比值检验均值差异","F = (B / 1) / (W / 4)　　p = P(F₁,₄ ≥ F观测)","F ≈ "+f(F,4)+"，原始 p "+alphaP(p)+"。Excel 可用 F.DIST.RT(F值,1,4) 复核。",2,[0,4]]
 ],"按 0.05 水平单独检验 "+name+"，"+(p<.05?"两组均值差异显著。":"尚无充分证据表明两组均值不同。"),[z.raw,z.table],bars(["A 均值","B 均值"],z.m,z.m.map(v=>f(v,4))));
});

function axes(z,mode){
 const v=z.eig.map(t=>t.l/(mode?1:5));
 return [tab("轴贡献",["轴","特征值","正值占比","A1 向量分量"],v.map((x,i)=>[i+1,f(x,6),x>1e-10?pct(z.eig[i].l/z.pos):"—",f(z.eig[i].v[0],4)])),
 tab("二维坐标",["样本","轴 1","轴 2"],z.xy.map((v,i)=>[samples[i],...v.map(x=>f(x,5))]))];
}
lab("s21-ordination","pca","用 PCA 寻找方差最大的方向","taxa","从样本的四个属比例出发，寻找样本间变异最大的方向。本例仅对列做中心化，未除以各列标准差。",a=>{
 const x=ab(a),z=pca(x),l=z.eig[0].l/5,s=z.pos/5;
 return view([
 ["每列减去自己的均值","Xᶜᵢⱼ = pᵢⱼ − p̄ⱼ","把每份样本排成一行。A1 的甲属为 "+f(x[0][0],4)+"，减去列均值 "+f(mean(col(x,0)),4)+" 后为 "+f(z.mat[0][0],4)+"。",1],
 ["找出方差最大的方向 v₁","S = XᶜᵀXᶜ / (n−1)　　S v₁ = λ₁v₁","S 是协方差矩阵。第一轴方差 λ₁ = "+f(l,5)+"，总方差 Σλ = "+f(s,5)+"。",2],
 ["把每个样本投影到该方向","得分 = Xᶜ v₁　　解释率 = λ₁ / Σλ","A1 的第一轴得分为 "+f(z.xy[0][0],4)+"。第一轴解释 "+pct(l/s)+" 的样本变异。",3]
 ],"横轴和纵轴是前两个主成分。A、B 组只用于给点着色，求轴时没有使用分组信息。轴的正负方向可以整体翻转。",[tab("中心化",["样本",...col(a,0)],z.mat.map((row,i)=>[samples[i],...row.map(v=>f(v,4))])),...axes(z,false)],scatter(z.xy));
});
lab("s21-ordination","pcoa","计算 PCoA 坐标与各轴解释率","taxa","把六份样本的 Bray–Curtis 距离矩阵变成点坐标，观察二维图保留了多少距离信息。这里用正特征值之和作分母。",a=>{
 const x=ab(a),d=distances(x),z=pca(d,true),e=z.eig[0],neg=count(z.eig,u=>u.l< -1e-10);
 return view([
 ["先对距离的平方做双中心化","Bᵢⱼ = −½ (D²ᵢⱼ − 行均 − 列均 + 总均)","均值都取自逐格平方后的矩阵。A1 与 B1 的 D 为 "+f(d[0][3],4)+"，对应 B 为 "+f(z.B[0][3],5)+"。",2,[0,4]],
 ["提取最大的正特征值","Bv = λv　　第一轴占比 = λ₁ / Σ正λ",f(e.l,5)+" / "+f(z.pos,5)+" ≈ "+pct(e.l/z.pos)+"。v 指单位长度的特征向量。",3],
 ["由向量分量得到坐标","坐标 xᵢₖ = √λₖ × vᵢₖ","A1 的横坐标为 √"+f(e.l,5)+" × "+f(e.v[0],4)+" ≈ "+f(z.xy[0][0],4)+"。",4]
 ],"此例有 "+neg+" 个负特征值。二维图只显示前两条正轴，点间距离可能失真。原图的 90.4% 只适用于报告自己的数据。",[matrix("距离",samples,d),matrix("矩阵 B",samples,z.B,4),...axes(z,true)],scatter(z.xy));
});
function isotonic(x,y){
 const p=x.map((v,i)=>i).sort((i,j)=>x[i]-x[j]),blocks=[],out=[];
 for(let k=0;k<p.length;){
  const start=k;while(k<p.length&&Math.abs(x[p[k]]-x[p[start]])<1e-10)k++;
  blocks.push(p.slice(start,k));
  const m=g=>mean(g.map(i=>y[i]));
  while(blocks.length>1&&m(blocks.at(-2))>m(blocks.at(-1))){const last=blocks.pop();blocks.at(-1).push(...last);}
 }
 blocks.forEach(g=>g.forEach(i=>out[i]=mean(g.map(j=>y[j]))));return out;
}
lab("s21b-nmds-principle","stress","从距离顺序手算 NMDS 的 Stress","stress","检查二维图是否保留原来的远近次序。先按原始距离排序，再找出最接近图上距离、且不递减的拟合值。",a=>{
 const x=col(a,1),y=col(a,2),fit=isotonic(x,y),e=y.map((v,i)=>sq(v-fit[i])),den=nz(ss(y)),num=sum(e),order=[0,1,2].sort((i,j)=>x[i]-x[j]);
 return view([
 ["按原始距离从小到大排列","图上距离 dᵢⱼ = √[(xᵢ−xⱼ)² + (yᵢ−yⱼ)²]","按原始顺序读取，图上三个距离依次为 "+seq(order.map(i=>y[i]))+"。"],
 ["合并违反升序的相邻区段","合并块拟合值 δ = 块内 d 的平均值","按相同顺序，单调拟合得到 "+seq(order.map(i=>fit[i]))+"。本例让并列原距离共用拟合值。"],
 ["比较残差与整张图的尺度","Stress-1 = √[Σ(d−δ)² / Σd²]","√("+f(num,5)+" / "+f(den,5)+") ≈ "+f(Math.sqrt(num/den),4)+"。所有不同样本对各计一次。"]
 ],"改动图上距离，观察次序错位如何影响 Stress。数值越小，图上距离越符合原始次序。三对数据只演示一次拟合。",[tab("拟合明细",["样本对","原始","图上 d","拟合 δ","残差²","d²"],order.map(i=>[a[i][0],x[i],y[i],f(fit[i]),f(e[i]),f(y[i]**2)]))]);
});


function permTable(z){
 return tab("全部分组",["序号","分到 A 的样本","组内秩均值","组间秩均值","R","伪 F"],z.res.map((r,i)=>[i+1,r.ids.map(j=>z.res.length===6?["A1","A2","B1","B2"][j]:samples[j]).join(" "),f(r.w,3),f(r.b,3),f(r.R,4),r.W===0&&r.T>0?"∞":f(r.F,4)]));
}
function pairTable(z,labels){
 return tab("样本对",["两份样本","关系","距离","距离秩","距离²"],z.ij.map(([i,j],k)=>[labels[i]+"–"+labels[j],labels[i][0]===labels[j][0]?"组内":"组间",f(z.ds[k],4),f(z.r[k],3),f(sq(z.ds[k]),5)]).sort((a,b)=>a[3]-b[3]));
}
lab("s22-anova","anosim","用 ANOSIM 检验组间分离程度","taxa","检验 A、B 两组之间的差异是否普遍大于各自内部的差异。每列是一份独立重复，保留组内变异。",a=>{
 const z=groupStats(ab(a));
 return view([
 ["对 15 个距离统一排名","组内对数 = 2 × C(3,2) = 6　　组间对数 = 3² = 9","组内平均秩为 "+f(z.w,3)+"，组间平均秩为 "+f(z.b,3)+"。并列距离取平均名次。",1],
 ["比较组间和组内的秩","R = (r̄间 − r̄内) / [6 × 5 / 4]","("+f(z.b,3)+" − "+f(z.w,3)+") / 7.5 ≈ "+f(z.R,4)+"。越接近 1，组间距离的秩越靠后。",1],
 ["保留每组 3 份重新分配","右尾 p = #{R* ≥ R} / 20","从 6 份中指定 3 份为 A 有 20 种方案。"+z.k+" 种达到或超过观察值，p = "+f(z.k/20,3)+"。",2]
 ],"本例允许独立样本之间交换组标签。配对或区组设计需要限制置换。组内离散程度不同也可能影响 R。",[pairTable(z,samples),permTable(z)]);
});
lab("s22-anova","permanova","用 PERMANOVA 评估分组解释的变异","taxa","用同一张距离矩阵估计分组能解释的变异比例，并检验观察到的伪 F 是否超过随机分组的水平。",a=>{
 const z=groupStats(ab(a)),{T,W,B,F}=z;
 check(T>1e-12&&W>1e-12,"总变异或组内变异为零，当前例子的伪 F 无法按有限值展示。");
 return view([
 ["总平方和与组内平方和","T = Σᵢ<ⱼ dᵢⱼ² / N　　W = Σ₍组₎ (Σ组内 dᵢⱼ² / n组)","15 对距离平方和除以 6 得 T = "+f(T,5)+"。两组分别除以组内样本数 3 再相加，W = "+f(W,5)+"。",1],
 ["提取分组解释的部分","B = T − W　　R² = B / T","组间平方和 B = "+f(B,5)+"。分组解释的变异比例为 "+pct(B/T)+"。",1],
 ["按自由度比较并置换","伪 F = [B / (g−1)] / [W / (N−g)]","g = 2，N = 6，伪 F = "+f(F,3)+"。右尾 p = #{F* ≥ F}/20 = "+z.kF+"/20 = "+f(z.kF/20,3)+"。",2]
 ],"这是单因素、两组等样本量的演示。R² 描述解释比例，p 衡量置换证据。组内离散差异也会影响结果。",[pairTable(z,samples),permTable(z)]);
});


lab("s25c-lefse-steps","kw","用 Kruskal–Wallis 检验筛选差异特征","lefse","先对每个候选属单独做 Kruskal–Wallis 检验。H 衡量各组平均秩偏离总体平均秩的程度。",a=>{
 function kw(r){
  const x=r.slice(1),z=ucalc(x),R=sum(z.r.slice(0,3)),S=21-R,groups=[...new Set(z.r)].map(v=>count(z.r,y=>y===v)),C=1-sum(groups.map(n=>n**3-n))/210;
  const H0=12/42*(R*R/3+S*S/3)-21;
  return {R,S,C,H0,H:H0/C,z};}
 const {R,S,C,H0,H,z}=kw(a[0]);
 check(C>0,"属 X 的六个数完全相同，无法计算 H。");
 return view([
 ["把属 X 的 6 个值统一排秩","Rⱼ = 第 j 组的秩和","按样本顺序，秩为 "+seq(z.r)+"。A 组秩和 "+R+"，B 组秩和 "+S+"。"],
 ["先算未校正的 H","H₀ = 12 Σ(Rⱼ²/nⱼ) / [N(N+1)] − 3(N+1)","12 × ("+R+"²/3 + "+S+"²/3) / 42 − 21 = "+f(H0,4)+"。"],
 ["相同数值的个数记为 t","C = 1 − Σ(t³−t)/(N³−N)　　H = H₀/C","C ≈ "+f(C,5)+"，H ≈ "+f(H,4)+"。本例两组等大，枚举 H* ≥ H 得 p = "+z.k+"/20 = "+z.p+"。"]
 ],"此处用精确枚举解释小样本。常用软件还会用自由度为组数减一的 χ² 近似。H、p 和后面的 LDA 分数各有不同含义。",[tab("秩与 H",["特征","A 秩和","B 秩和","并列因子","H","精确 p"],a.map(r=>{const w=kw(r);return [r[0],w.R,w.S,f(w.C,4),f(w.H,4),w.C>0?w.z.p:"无定义"];}))]);
});
lab("s25c-lefse-steps","subclass","比较各子组的差异方向","subclass","假设 A、B 为处理，每个处理又在两个地点取样。把 A 的每个子组分别与 B 的每个子组比较。",a=>{
 const m=a.flatMap(r=>a.map(s=>{const x=r.slice(1,3),y=s.slice(3),u=ucalc(x.concat(y)),d=mean(x)-mean(y);return [r[0],s[0],f(d),u.u,f(u.p,4),Math.sign(d)];}));
 return view([
 ["先看每个子组的典型值","两份重复的中位数 = (x₁ + x₂) / 2","地点 1 中 A 的中位数为 "+f(mean(a[0].slice(1,3)))+"，B 为 "+f(mean(a[0].slice(3)))+"。每个数是属 X 的百分比。"],
 ["做跨处理的子组比较","Δᵢⱼ = 中位数(Aᵢ) − 中位数(Bⱼ)","2 × 2 = 4 对比较，差值为 "+col(m,2).join("、")+" 个百分点。"],
 ["把方向和检验分开看","Uₐ = Rₐ − 2×3/2　　p = #{|U*−2| ≥ |U−2|}/6","第一对的 U 为 "+m[0][3]+"，精确双侧 p 为 "+m[0][4]+"。4 对差值"+(m.every(r=>r[5]===1)||m.every(r=>r[5]===-1)?"方向一致。":"未呈现严格一致的方向。")]
 ],"每个子组只有 2 份样本，只适合展示比较逻辑。LEfSe 的子组检验还受最小样本数、阈值和子组设置影响。",[tab("四对比较",["A 来源","B 来源","中位数差","Uₐ","双侧 p"],m.map(r=>r.slice(0,5)))]);
});
// Fisher's two-group projection for X and Y. J is distinct from LEfSe's per-feature score.
function ldaExample(a){
 const [x,y]=part(a.slice(0,2));
 const stats=v=>{
  const m=[mean(v.slice(0,3)),mean(v.slice(3))],r=v.map((t,i)=>t-m[+(i>=3)]);
  return {m,r,d:m[0]-m[1],s:ss(r)/2};
 };
 const X=stats(x),Y=stats(y),c=dot(X.r,Y.r)/2;
 check(X.s*Y.s-c*c>1e-12,"两个属的组内变化不足以确定独立方向，请调整模拟丰度或还原。");
 const u=Y.s*X.d-c*Y.d,v=X.s*Y.d-c*X.d,n=Math.max(Math.abs(u),Math.abs(v));
 check(n>1e-12,"两组的平均丰度向量相同，无法凭均值差确定判别方向。");
 const directions=[[1,1],[1,0],[u/n,v/n]].map(([a,b],i)=>{
  const z=x.map((t,j)=>a*t+b*y[j]),{m,d,s}=stats(z);
  return {name:["X + Y","只看 X","LDA 方向"][i],a,b,z,m,d,s,J:d*d/s};
 });
 return {x,y,directions};
}
lab("s25c-lefse-steps","lda","LDA 的原理","lefse","用属 X、Y 的相对丰度给六份模拟样本做投影。A、B 是组别，组内各有三份样本。属 Z 不参与这次演示。",a=>{
 const {x,y,directions}=ldaExample(a),t=directions[2];
 return view([
 ["把两个属的丰度合成一个数","z = a × X + b × Y","先让 a 和 b 都为 1。A1 的投影值是 "+f(x[0])+" + "+f(y[0])+" = "+f(directions[0].z[0])+"。每个样本都使用相同的系数。"],
 ["比较组间差距和组内波动","J = (A 组均值 − B 组均值)² ÷ (s²A + s²B)","s² 是一组投影值的样本方差。两组各有三份样本。X + Y 的 J 为 "+f(directions[0].J,3)+"，只用 X 时为 "+f(directions[1].J,3)+"。"],
 ["选择 J 最大的方向","最优系数向量与 S⁻¹(μA − μB) 成比例","S 是两组组内协方差矩阵之和，μ 是组均值向量。本例取 a ≈ "+f(t.a,4)+"，b ≈ "+f(t.b,4)+"，得到 J ≈ "+f(t.J,3)+"。"]
 ],"z 表示一个样本在判别轴上的位置，J 衡量一个方向的区分能力。LEfSe 还要估计每个候选特征的效应量，才能画出条形图。",[
 tab("样本投影",["样本","X","Y","X + Y","LDA 投影"],samples.map((name,i)=>[name,x[i],y[i],f(x[i]+y[i],4),f(t.z[i],4)])),
 tab("方向比较",["方向","A 均值","B 均值","均值差²","方差和","J"],directions.map(r=>[r.name,...r.m.map(v=>f(v,4)),f(r.d*r.d,4),f(r.s,4),f(r.J,4)]))
 ]);
});

// 06 • Linking taxa, functional categories and sample measurements
const flow=(a,t,k,j)=>sum(a.filter(r=>(!t||r[1]===t)&&(!k||r[2]===k)).map(r=>r[j]));
lab("s31-circos-contribution","circos","用基因丰度估计类群对功能的贡献","link","每个基因只出现一行，S1 和 S2 为各基因的相对丰度值，单位相同。把类群和功能同时固定，再相加得到连接权重。",a=>{
 const x=flow(a,"甲属","GH",3),u=nz(flow(a,"甲属",null,3)),v=nz(flow(a,null,"GH",3)),n=sum(col(a,3));
 const m=["甲属","乙属","丙属"].map(t=>[t,...["GH","GT","CE",null].map(k=>f(flow(a,t,k,3)))]);
 return view([
 ["找出两种标签都符合的行","Wₜₖ = Σ 同属 t 且同功能 k 的基因丰度","S1 中 g1 和 g2 同属甲属、功能同为 GH。连接权重 W = "+a[0][3]+" + "+a[1][3]+" = "+f(x)+"。"],
 ["从类群端看","GH 在甲属内的比例 = W甲,GH / Σₖ W甲,ₖ","甲属总量 "+f(u)+"，其中 GH 的比例为 "+pct(x/u)+"。"],
 ["从功能端看","甲属对 GH 的贡献 = W甲,GH / Σₜ Wₜ,GH","GH 总量 "+f(v)+"，其中甲属占 "+pct(x/v)+"。在全部连接中，这条带占 "+pct(x/n)+"。",1,[0,1]]
 ],"同一条连接带有同一个权重。问甲属主要携带什么功能就看行合计，问 GH 主要来自哪些属就看列合计。",[tab("S1 交叉表",["类群","GH","GT","CE","行合计"],[...m,["列合计",...["GH","GT","CE",null].map(k=>f(flow(a,null,k,3)))]])]);
});
lab("s33-network","network","用相关检验筛选微生物网络连线","net","在 6 份独立样本中，两两比较 4 个属的丰度变化。对 6 个 p 值做 BH 校正，保留 |ρ| ≥ 0.5 且校正后 p &lt; 0.05 的连线。",a=>{
 const x=part(a),idx=pairs(a),stats=idx.map(([i,j])=>exact(x[i],x[j]));
 check(transpose(x).every(r=>sum(r)<=100.000001),"每列所列属的百分比之和须不超过 100%。");
 check(stats.every(z=>Number.isFinite(z[0])),"某个属的丰度恒定，无法计算秩相关。");
 const q=bh(col(stats,1)),keep=stats.map(([r],i)=>Math.abs(r)>=.5&&q[i]<.05);
 const m=idx.map(([i,j],k)=>[a[i][0]+"–"+a[j][0],f(stats[k][0],3),stats[k][2],f(stats[k][1],5),f(q[k],5),keep[k]?(stats[k][0]>0?"正":"负"):"—"]);
 const deg=a.map((_,i)=>count(idx,(v,k)=>keep[k]&&v.includes(i)));
 return view([
 ["先算每一对的关联","ρ = cor(秩 X, 秩 Y)　　检验数 = 4×3/2","甲属与乙属的 ρ 为 "+m[0][1]+"。双侧精确 p = "+m[0][2]+" / 720 ≈ "+m[0][3]+"。",1],
 ["六个 p 值一起做 BH 校正","保留边 = |ρ| ≥ 0.5 且 调整 p < 0.05","校正后有 "+sum(keep)+" 条边。正相关表示同向变化，负相关表示反向变化。",1],
 ["计算每个节点的度","度 kᵢ = Σⱼ≠ᵢ 1[保留 i 与 j 的边]","甲、乙、丙、丁属的度依次为 "+seq(deg)+"。度数之和 = 2 × 边数 = "+sum(deg)+"。",2]
 ],"网络保留 "+sum(keep)+" 条边。共同环境和相对丰度的分母都可能影响相关性。仅凭连线无法判定合作或竞争。",[tab("边列表",["配对","ρ","极端数","原始 p","BH 调整 p","方向"],m),tab("节点",["类群","平均丰度","度"],x.map((r,i)=>[a[i][0],f(mean(r))+"%",deg[i]]))]);
});

// Worksheet controls. Data with matching keys share a single in-memory copy.
const letter=i=>String.fromCharCode(65+i),addr=(i,j)=>letter(j)+(i+2);
const labels={alphaCounts:"物种计数",genes:"基因读段数",taxa:"类群丰度",link:"联合丰度",qc:"双端原表",asm:"组装原表",net:"属丰度",phred:"质量值",lefse:"模拟丰度（%）"};
// Each step points to a tab number and the relevant spreadsheet address.
const positions={
 phred:["0C2","1D4","1E9"],
 tpm:["1B3","1B2","2B3"],
 pearson:["1B2","2D2","3C2"],
 pca:["1B2","2B2","3B2"],pcoa:["2E2","3C2","4B2"],
 stress:["1C3","1D3","1E3"],anova:["1C2","2B2","2E2"],
 anosim:["1D2","2E2","2B21"],
 permanova:["1E2","2F2","2F2"],
 kw:["1B2","1E2","1F2"],subclass:["0B2","1C2","1E2"],
 lda:["1D2","2F3","2F4"],
 circos:["0D2","1E2","1B2"],
 network:["1B2","1E2","2C2"]
};
const inputOf=o=>tab(labels[o.key]||"输入表",data[o.key][0],data[o.key].slice(1));
const edits=key=>!source[key], actions=(o,op)=>$('[data-op="'+op+'"]',o.s);
const numeric=(key,r,c)=>edits(key)&&typeof originals[key][r+1][c]==="number";
function validate(key,r,c,x) {
 if(!Number.isFinite(x)||x<0||x>1e12)return false;
 if(!["taxa","link","net","stress","lefse","subclass","over"].includes(key)&&!Number.isSafeInteger(x))return false;
 if(key==="phred"&&x>93||key==="stress"&&c===1&&x>1)return false;
 if(["lefse","subclass","net"].includes(key)&&x>100)return false;
 return true;
}
function showAddress(o,i,j) {
 const {s}=o,v=o.tabs[o.idx],t=$(".wb-surface",s);
 $(".wb-fx b",s).textContent=addr(i,j);
 $(".wb-fx span",s).textContent=v.rows[i][0]+"  ·  "+v.h[j]+"   =   "+v.rows[i][j];
 for(const e of t.querySelectorAll(".wb-picked"))e.classList.remove("wb-picked");
 const cell=$('[data-at="'+i+","+j+'"]',t);
 cell?.classList.add("wb-picked");
}
function draw(o) {
 const {s,idx,key}=o,v=o.tabs[idx];
 $(".wb-tabs",s).innerHTML=o.tabs.map((t,i)=>'<button data-tab="'+i+'" aria-pressed="'+(i===idx)+'">'+t.name+'</button>').join("");
 const t=$(".wb-surface",s);
 let html='<table aria-label="'+v.name+'"><thead><tr><th></th>'+v.h.map((_,j)=>'<th>'+letter(j)+'</th>').join("")+'</tr><tr><th>1</th>'+v.h.map(x=>'<th>'+esc(x)+'</th>').join("")+'</tr></thead><tbody>';
 v.rows.forEach((r,i)=>{
  html+='<tr><th>'+(i+2)+'</th>';
  r.forEach((x,j)=>{
   const canEdit=!idx&&numeric(key,i,j);
   const digits=String(x).length, address=addr(i,j);
   html+='<td data-at="'+i+','+j+'" class="'+(canEdit?'wb-edit':'')+'">'+(canEdit?'<input type="text" inputmode="decimal" autocomplete="off" spellcheck="false" aria-label="'+address+' '+r[0]+' '+v.h[j]+'" style="width:'+Math.max(3,digits+1)+'ch" value="'+x+'">':esc(x))+'</td>';
  });
  html+='</tr>';
 });
 t.innerHTML=html+"</tbody></table>";
 t.scrollTop=t.scrollLeft=0;
 showAddress(o,0,1);
}
function stop(o){
 clearInterval(o.timer);o.timer=null;actions(o,"play").textContent="播放步骤";
}
function highlight(o,i){
 o.step=i;
 const {s}=o;
 s.querySelectorAll(".wb-line").forEach((e,j)=>{e.setAttribute("aria-pressed",i===j);});
 if(i<0)return;
 const id=s.id.slice(5),pointer=positions[id][i];
 o.idx=Number(pointer[0]);
 draw(o);
 const table=o.tabs[o.idx];
 const target=[Math.min(Number(pointer.slice(2))-2,table.rows.length-1),pointer.charCodeAt(1)-65];
 showAddress(o,...target);
 const plane=$(".wb-surface",s),active=$(".wb-picked",plane);
 if(active){
   plane.scrollLeft=Math.max(0,active.offsetLeft-plane.clientWidth*.52);
   plane.scrollTop=Math.max(0,active.offsetTop-plane.clientHeight*.55);
 }
 actions(o,"step").textContent=i===2?"从头看":"下一步";
}
function calculate(o,keepInput=false){
 const {s,key}=o, input=inputOf(o);
 const ref=$(".ref",s);
 const link=byKey.get(key).length;
 ref.textContent=edits(key)?"蓝色数字可编辑"+(link>1?" · "+link+" 页共用数据":"")+" · 还原可恢复初值":"原表只读 · 保留原报告精度";
 actions(o,"reset").hidden=!edits(key);
 const stepBox=$(".wb-steps",s),answer=$(".wb-answer",s);
 stop(o);o.step=-1;actions(o,"step").textContent="下一步";
 try{
  const result=o.compute(input.rows);
  o.result=result;o.tabs=[input,...result.tabs];
  stepBox.innerHTML=result.steps.map(([name,eq,detail],k)=>'<button class="wb-line" data-step="'+k+'" aria-pressed="false"><b><i>0'+(k+1)+'</i>'+esc(name)+'</b><strong>'+esc(eq)+'</strong><span>'+esc(detail)+'</span></button>').join("");
  $(".wb-graph",s).innerHTML=result.graph;
  answer.innerHTML="<b>结果解读</b><span>"+esc(result.reading)+"</span>";
  actions(o,"step").disabled=actions(o,"play").disabled=false;
 }catch(err){
  if(!(err instanceof RangeError))throw err;
  o.result=null;o.tabs=[input];o.idx=0;
  stepBox.innerHTML='<div class="wb-invalid">'+esc(err.message)+'</div>';
  $(".wb-graph",s).innerHTML="";
  answer.innerHTML="<b>检查输入</b><span>修改蓝色单元格或还原这张表后，计算会自动恢复。</span>";
  actions(o,"step").disabled=actions(o,"play").disabled=true;
 }
 if(keepInput){
  $(".wb-tabs",s).innerHTML=o.tabs.map((t,i)=>'<button data-tab="'+i+'" aria-pressed="'+(i===0)+'">'+t.name+'</button>').join("");
 }else{if(!o.tabs[o.idx])o.idx=0;draw(o);}
}
function refresh(o,keepInput=false) {
 for(const x of byKey.get(o.key)){
  calculate(x,keepInput&&x===o);
  if(x.s.classList.contains("method-slide")&&x.s.classList.contains("diagram-visible"))x.renderFigure();
 }
}
function note(o,msg){$(".wb-fx span",o.s).textContent=msg;}
function write(o,i,j,txt){
 const n=Number(txt);
 if(!txt.trim()||!validate(o.key,i,j,n))return false;
 data[o.key][i+1][j]=n;return true;
}
function bind(o) {
 const {s,key}=o, surface=$(".wb-surface",s);
 surface.setAttribute("data-prevent-swipe","");
 let next=s.nextElementSibling;
 while(next?.classList.contains("wb-page"))next=next.nextElementSibling;
 if(next?.id){
  const forward=document.createElement("button");forward.type="button";
  forward.dataset.jump=next.id;forward.textContent=next.id==="s39-closing"?"联系方式":"继续讲解";
  forward.title=next.dataset.nav;
  $(".folio",s).appendChild(forward);
 }
 if(s.id==="calc-network"){
  const home=document.createElement("button");
  home.type="button";home.dataset.jump="s04-pipeline-map";home.textContent="回到流程图";
  $(".folio",s).appendChild(home);
 }
 const where=e=>e.target.closest("td")?.dataset.at.split(",").map(Number);
 const point=e=>{const c=where(e);if(c)showAddress(o,...c);};
 surface.addEventListener("click",point);
 surface.addEventListener("focusin",e=>{point(e);e.target.select?.();});
 surface.addEventListener("input",e=>{
  const [i,j]=where(e),x=e.target;
  if(write(o,i,j,x.value)){
    x.removeAttribute("aria-invalid");x.style.width=Math.max(3,x.value.length+1)+"ch";
    refresh(o,true);showAddress(o,i,j);
  }else{
    x.setAttribute("aria-invalid","true");note(o,"数值超出范围或格式有误，结果沿用上次有效值。");
  }
 });
 surface.addEventListener("focusout",e=>{
  if(e.target.tagName!=="INPUT")return;
  const [i,j]=where(e);e.target.value=data[key][i+1][j];e.target.removeAttribute("aria-invalid");showAddress(o,i,j);
 });
 surface.addEventListener("keydown",e=>{
  const move={ArrowUp:[-1,0],ArrowDown:[1,0],Enter:[e.shiftKey?-1:1,0],ArrowLeft:[0,-1],ArrowRight:[0,1]}[e.key];
  if(!move||e.altKey||e.ctrlKey||e.shiftKey&&e.key!=="Enter")return;
  e.preventDefault();e.stopPropagation();
  const [i,j]=where(e),next=$('[data-at="'+(i+move[0])+','+(j+move[1])+'"] input',surface);
  if(next)next.focus();else if(e.key==="Enter")e.target.blur();
 });
 surface.addEventListener("paste",e=>{
  const txt=e.clipboardData.getData("text/plain").trim();
  if(!/[\t\n]/.test(txt))return;
  e.preventDefault();
  const [i,j]=where(e),multi=txt.split(/\r?\n/).map(row=>row.split("\t"));
  if(!multi.every((row,y)=>row.length===multi[0].length&&row.every((x,z)=>x.trim()&&data[key][i+1+y]&&numeric(key,i+y,j+z)&&validate(key,i+y,j+z,Number(x))))){
   note(o,"粘贴区域须在蓝色数字范围内，且全部为有效数值。");return;
  }
  multi.forEach((row,y)=>row.forEach((x,z)=>write(o,i+y,j+z,x)));
  refresh(o);showAddress(o,i,j);
 });
 s.addEventListener("click",e=>{
  const b=e.target.closest("button");if(!b||Reveal.isOverview())return;
  if(b.hasAttribute("data-tab")){stop(o);o.idx=Number(b.dataset.tab);draw(o);return;}
  if(b.hasAttribute("data-step")){stop(o);highlight(o,Number(b.dataset.step));return;}
  switch(b.dataset.op) {
   case "play":
    if(o.timer){stop(o);break;}
    highlight(o,o.step<0||o.step===2?0:o.step+1);
    if(o.step===2)break;
    b.textContent="暂停";
    o.timer=setInterval(()=>{highlight(o,o.step+1);if(o.step===2)stop(o);},5200);
    break;
   case "step":stop(o);highlight(o,(o.step+1)%3);break;
   case "reset":data[key]=structuredClone(originals[key]);o.idx=0;refresh(o);break;
   case "csv":{
    const t=o.tabs[o.idx],csv=[t.h,...t.rows].map(row=>row.map(x=>'"'+String(x).replaceAll('"','""')+'"').join(",")).join("\r\n");
    const url=URL.createObjectURL(new Blob(["\ufeff",csv],{type:"text/csv;charset=utf-8"})),a=document.createElement("a");
    a.href=url;a.download=(source[key]?"原表复算":"教学模拟")+"-"+s.id+"-"+t.name+".csv";a.click();
    setTimeout(()=>URL.revokeObjectURL(url),5000);break;
   }
  }
 });
}
// These two worked examples open with the geometry. The worksheet keeps the same URL.
function illustratedLab(id,buttonLabel,backId,backLabel){
 const o=labs.find(item=>item.s.id==="calc-"+id),s=o.s;
 const panel=document.createElement("div"),switcher=document.createElement("button");
 panel.className="lesson-figure";panel.id="diagram-"+id;
 switcher.type="button";switcher.className="diagram-toggle";
 switcher.setAttribute("aria-controls",panel.id);
 $(".slide-head",s).append(switcher);
 $(".wb-goal",s).before(panel);
 const back=$(".folio [data-jump]",s);
 back.dataset.jump=backId;back.textContent=backLabel;
 function toggle(graphic){
  stop(o);o.pauseFigure?.();
  s.classList.toggle("diagram-visible",graphic);
  panel.hidden=!graphic;
  switcher.textContent=graphic?buttonLabel:"返回图解";
  switcher.setAttribute("aria-expanded",String(graphic));
  if(graphic&&o.renderFigure)o.renderFigure();
 }
 switcher.addEventListener("click",()=>toggle(panel.hidden));
 toggle(true);
 return {o,s,panel,switcher};
}
// Method choice comes first. The optional spreadsheet shares the same six samples.
function setupMethods(){
 const table=(head,rows)=>'<table class="method-data"><thead><tr>'+head.map(t=>'<th>'+t+'</th>').join("")+'</tr></thead><tbody>'+rows.map(r=>'<tr>'+r.map(t=>'<td>'+t+'</td>').join("")+'</tr>').join("")+'</tbody></table>';
 const cases={
  anova:{
   title:"两组的指标均值比较",
   use:"对照组 A 和处理组 B 各有 3 份独立样本。每份样本得到一个指标值。单因素方差分析（ANOVA）检验两组该指标的总体均值是否相等。",
   limit:"普通 ANOVA 要求样本独立、残差近似正态、各组方差相近。每组只有 3 份样本，这些条件很难充分核实。",
   takeaway:"同一批样本的不同指标可能得出不同结论。若同时检验多项指标，需要考虑多重比较校正。",
   next:["s24-metastats-boxplot","单个类群的丰度差异"],
   example:rows=>{
    const {m,v,F,p}=anova(rows),{name,digits}=alphaMetric;
    const values=[0,1].map(i=>[i?"B 处理":"A 对照",...v.slice(3*i,3*i+3).map(y=>y.toFixed(digits)),m[i].toFixed(digits)]);
    const result=p<.05?"B 组的 "+name+" 均值显著"+(m[1]>m[0]?"高于":"低于")+" A 组。":"尚无充分证据表明两组的 "+name+" 均值不同。";
    return table(["组别","重复 1","重复 2","重复 3","均值"],values)+
     '<p>F = 组间均方 ÷ 组内均方。组内波动相同，均值相差越大，F 越大。</p>'+
     '<strong>F = '+f(F,3)+'　原始 p '+esc(alphaP(p))+'</strong><p>按 0.05 水平单独检验，'+result+'</p>';
   }
  },
  anosim:{
   lead:"对照组 A 和处理组 B 各有 3 份独立样本。根据 4 个属的相对丰度计算 Bray–Curtis 距离，看看同组样本是否更相似。",
   title:"把 15 对样本按距离从小到大排序",
   use:"相似性分析（ANOSIM）适合比较一个因素划分的各组。把距离从小到大排序，名次叫作秩。组间平均秩比组内高得越多，R 就越大。",
   limit:"若某一组内部特别分散，也可能影响 R。这个检验无法告诉我们处理解释了多少变异。",
   takeaway:"R 描述分离程度，p 衡量统计证据。每组仅三份样本时，即使分离明显，统计证据也可能不足。",
   next:["calc-permanova","分组解释的变异"],
   example:x=>{
    const z=groupStats(x),p=z.k/20;
    return table(["样本对","举例","对数","平均秩"],[["组内","A1 与 A2",6,f(z.w,2)],["组间","A1 与 B1",9,f(z.b,2)]])+
     '<p>组内包括 A 组内部和 B 组内部的样本对。组间的每一对都由一份 A 组样本和一份 B 组样本组成。</p>'+
     '<strong>R = '+f(z.R,3)+'　置换 p = '+p.toFixed(2)+'</strong><p>'+(z.R>.99999?'本例所有组间距离都排在组内距离之后。':z.R>1e-9?'本例组间平均秩高于组内平均秩。':z.R< -1e-9?'本例组间平均秩低于组内平均秩。':'本例组间与组内平均秩相同。')+'在 0.05 水平下，证据仍不充分。</p>';
   }
  },
  permanova:{
   lead:"沿用同一张 Bray–Curtis 距离矩阵。群落组成的总变异中，有多大比例与处理分组有关？",
   title:"把群落变异分为两部分",
   use:"置换多元方差分析（PERMANOVA）适合估计分组能解释多少群落变异。设计允许时，还能同时纳入地点、处理等多个因素。",
   limit:"R² 表示解释比例。伪 F 比较组间与组内的变异，置换 p 值衡量证据。若两组内部的分散程度差别很大，解读分组效应要格外谨慎。",
   takeaway:"配对或区组设计需要限制置换。要进一步找出哪些类群存在差异，还需逐个比较。",
   next:["s21a-phylogeny","系统发育树与亲缘关系"],
   example:x=>{
    const z=groupStats(x),r=z.B/z.T;
    check(z.T>1e-12&&z.W>1e-12,"总变异或组内变异为零，请调整数据。");
    const bar=r>=0&&r<=1?'<div class="method-bar" aria-hidden="true"><i style="width:'+r*100+'%"></i></div>':'';
    return bar+table(["变异来源","所占比例"],[["处理分组解释的部分",pct(r)],["组内剩余的部分",pct(1-r)]])+
     '<strong>R² = '+f(r,3)+'　伪 F = '+f(z.F,2)+'　p = '+(z.kF/20).toFixed(2)+'</strong><p>'+(r>=0?'在这六份样本中，分组解释了 '+pct(r)+' 的群落变异。':'当前距离的组间平方和为负，不能按通常的解释比例解读。')+'按 0.05 的显著性水平，置换检验尚未提供充分证据。</p>';
   }
  }
 };
 for(const [id,t] of Object.entries(cases)){
  const alpha=id==="anova";
  const {o,s,panel}=illustratedLab(id,"展开模拟演算",alpha?"calc-shannon":"s22-anova",alpha?"回看 α 多样性指数":"两种检验怎么选");
  s.classList.add("method-slide");
  const forward=$(".folio button:last-child",s);
  forward.dataset.jump=t.next[0];forward.textContent=t.next[1];forward.title=t.next[1];
  $('.folio [data-reading]',s).dataset.reading=alpha?"alpha-anova":"tests";
  if(id==="anosim")forward.insertAdjacentHTML("beforebegin",'<button type="button" data-reading="anosim-report">原报告箱线图</button>');
  panel.innerHTML=`${alpha?"":'<p class="fig-lead">'+t.lead+'</p>'}<div class="method-body"><div class="method-text"><h3>${alpha?"一次检验一个指标":"检验目的与原理"}</h3><p>${t.use}</p><h3>${id==="permanova"?"结果解读":"适用条件与限制"}</h3><p>${t.limit}</p></div><div class="method-example"><div class="method-label">模拟数据　/　每组三份独立样本</div><h3>${t.title}</h3><div class="method-values"></div></div></div><div class="fig-take"><b>${id==="anova"?"多项指标":id==="anosim"?"R 与 p 的含义":"从群落到类群"}</b><span>${t.takeaway}</span></div>`;
  o.renderFigure=()=>{
   const values=$(".method-values",panel);
   if(alpha)$(".method-example h3",panel).textContent=alphaMetric.name+" 的组间比较";
   try{values.innerHTML=t.example(alpha?inputOf(o).rows:ab(inputOf(o).rows));}
   catch(e){if(!(e instanceof RangeError))throw e;values.textContent=e.message+" 可展开演算表还原数据。";}
  };
  if(alpha){
   const choices=$(".wb-goal",s);
   panel.before(choices);
   choices.className="alpha-select";
   choices.setAttribute("role","group");
   choices.setAttribute("aria-label","选择一项 α 多样性指标");
   choices.innerHTML=alphaMetrics.map((metric,i)=>'<button type="button" data-alpha="'+i+'" aria-pressed="'+(metric===alphaMetric)+'">'+metric.name+'</button>').join("")+'<span aria-live="polite">'+alphaMetric.hint+'</span>';
   $(".method-values",panel).setAttribute("aria-live","polite");
   choices.addEventListener("click",e=>{
    const button=e.target.closest("[data-alpha]");
    if(!button||Reveal.isOverview())return;
    const metric=alphaMetrics[Number(button.dataset.alpha)];
    if(metric===alphaMetric)return;
    alphaMetric=metric;
    choices.querySelectorAll("button").forEach(b=>b.setAttribute("aria-pressed",String(b===button)));
    $("span",choices).textContent=metric.hint;
    const step=o.step;
    calculate(o);
    if(o.result&&step>=0)highlight(o,step);
    o.renderFigure();
   });
  }
  o.renderFigure();
 }
}

function setupLda(){
 const {o,s,panel}=illustratedLab("lda","查看投影演算","s25c-lefse-steps","回看 LEfSe 三步");
 s.classList.add("method-slide","lda-lesson");
 const more=$(".folio [data-reading]",s);
 more.dataset.reading="lda";more.textContent="LDA 与 LEfSe 得分";
 $(".folio button:last-child",s).textContent="看报告条形图";
 panel.innerHTML=`<p class="fig-lead">已知样本组别，线性判别分析（LDA）怎样给属 X 和属 Y 分配权重，让两组在一条轴上尽量分开？</p>
 <div class="method-body"><div class="method-example lda-plot">
 <div class="tree-choices"><b>模拟样本</b><button data-dir="0">X + Y</button><button data-dir="1">只看 X</button><button data-dir="2">LDA 方向</button></div>
 <div class="lda-row lda-head"><b>样本</b><span>X%</span><span>Y%</span><span>投影位置</span><b>z</b></div>
 ${samples.map((name,i)=>'<div class="lda-row lda-point '+(i<3?'lda-a':'lda-b')+'"><b>'+name+'</b><span></span><span></span><div><i></i></div><b></b></div>').join("")}
 <div class="lda-ticks"><span></span><span></span><span></span></div>
 <p class="lda-caption">圆点越靠右，z 越大。切换方向时横轴刻度随之改变。</p></div>
 <div class="method-text">
 <h3>把两个丰度合成一个数</h3><p>用 z = aX + bY 表示一个样本的位置。改变权重 a、b，六个样本的位置就会一起改变。</p>
 <h3>怎样才算分得好？</h3><p>同组的点尽量集中，两组的均值尽量远。LDA 寻找让下面这个比值最大的方向。</p>
 <div class="lda-formula">J = 两组均值之差的平方 ÷ 两组方差之和</div>
 <div class="lda-result" aria-live="polite"></div>
 </div></div>
 <div class="fig-take"><b>联系 LEfSe</b><span>z 是样本的投影值，J 评价投影方向。LEfSe 进一步估计各类群区分两组的效应，用条形图展示。</span></div>`;
 let dir=0;
 function render(){
  const ans=$(".lda-result",panel);
  let values;
  try{values=ldaExample(data.lefse.slice(1));}
  catch(e){if(!(e instanceof RangeError))throw e;$(".lda-plot",panel).hidden=true;ans.textContent=e.message;return;}
  $(".lda-plot",panel).hidden=false;
  const {x,y,directions}=values,d=directions[dir];
  for(const b of panel.querySelectorAll("[data-dir]"))b.setAttribute("aria-pressed",String(Number(b.dataset.dir)===dir));
  const lo=Math.min(...d.z),hi=Math.max(...d.z),pad=.08*(hi-lo);
  panel.querySelectorAll(".lda-point").forEach((r,i)=>{
   const el=r.children;
   el[1].textContent=f(x[i]);el[2].textContent=f(y[i]);el[4].textContent=f(d.z[i],2);
   $("i",r).style.left=(100*(d.z[i]-lo+pad)/(hi-lo+2*pad))+"%";
  });
  $(".lda-ticks",panel).innerHTML=[lo-pad,(hi+lo)/2,hi+pad].map(t=>"<span>"+f(t,1)+"</span>").join("");
  const eq=dir===0?"X + Y":dir===1?"X":f(d.a,4)+"X "+(d.b<0?"− ":"+ ")+(Math.abs(d.b)===1?"":f(Math.abs(d.b),4))+"Y";
  ans.innerHTML='<strong>z '+(dir===2?"≈ ":"= ")+eq+'　 J ≈ '+f(d.J,2)+'</strong><p>A 组均值 '+f(d.m[0],2)+'，B 组均值 '+f(d.m[1],2)+'。'+(dir===2?'这个方向使 J 最大。':'最佳方向的 J 约为 '+f(directions[2].J,2)+'。')+'</p>';
 }
 panel.addEventListener("click",e=>{
  const b=e.target.closest("[data-dir]");if(!b)return;
  dir=Number(b.dataset.dir);render();
 });
 o.renderFigure=render;
 render();
}

function setupPca(){
 const {o,panel,s}=illustratedLab("pca","查看四属演算","s21-ordination","回看排序图");
 panel.innerHTML=`<p class="fig-lead">每个点代表一份模拟样本。用甲、乙两属的相对丰度分别减去各自的均值。转动绿线，观察橙色投影点何时最分散。</p>
 <div class="fig-columns pca-columns">
 <div class="fig-plot pca-plot">
  <div class="pca-key"><span>● 样本点</span><span>○ 轴上投影</span><span>┄ 垂线</span></div>
  <svg class="pca-plane" viewBox="0 0 700 410" role="img" aria-label="六份样本的散点和投影，样本固定，投影随过中心的直线转动">
   <g stroke="#afc2c0" stroke-width="1.5"><path d="M38 205H662M350 10V400"/></g>
   <g font-size="20" fill="#375662"><text x="365" y="27">乙属</text><text x="656" y="233" text-anchor="end">甲属</text></g>
   <g class="pca-guides"></g>
   <g class="pca-direction"><line x1="-226" y1="0" x2="226" y2="0" stroke="#137065" stroke-width="4"/><path d="M232 0L214 -8V8Z" fill="#137065"/></g>
   <g class="pca-raw"></g>
   <g class="pca-casts"></g>
   <circle cx="350" cy="205" r="4" fill="#16373c"/>
   <text x="362" y="226" font-size="18" fill="#38535a">0</text>
  </svg>
  <label class="pca-angle" data-prevent-swipe>角度 <input aria-label="投影轴角度" type="range" min="0" max="180" step="0.1" value="0"><output></output></label>
 </div>
 <div class="pca-notes">
  <div class="pca-controls"><button type="button" data-turn="play">播放旋转</button><button type="button" data-turn="min">最小方差</button><button type="button" data-turn="max">最大方差 PC1</button></div>
  <div class="pca-metric">投影方差 <strong></strong><span></span></div>
  <svg class="pca-curve" viewBox="0 0 675 152" role="img" aria-label="投影方差随角度变化，橙点标出当前方向，峰顶是第一主成分方向">
   <path d="M24 10V120H651" fill="none" stroke="#91a9af" stroke-width="1.6"/>
   <path class="pc-area" fill="#d9e9f1"/><path class="pc-line" fill="none" stroke="#1a638b" stroke-width="4"/>
   <g fill="#456471" font-size="19" text-anchor="middle"><text x="24" y="146">0°</text><text x="337" y="146">90°</text><text x="651" y="146">180°</text></g>
   <g class="pc-peak"><circle r="5" fill="#1a638b"/><text y="-9" fill="#164969" font-size="19"></text></g>
   <line class="pc-pointer" stroke="#b74624" stroke-width="2" stroke-dasharray="5 3" y2="120"/>
   <circle class="pc-current" r="7.5" fill="#bd492b" stroke="#fff" stroke-width="2"/>
  </svg>
  <p>从中心沿绿线量到投影点，顺箭头为正，反向为负，得到投影得分 t。投影点离中心越远，t² 越大。θ 是绿线与横轴的夹角，x、y 是减去均值后的比例。</p>
  <div class="pc-equation">t = x cos θ + y sin θ</div>
  <div class="pc-calc"></div>
 </div></div>
 <div class="fig-take"><b>第一主成分 PC1</b><span></span></div>`;
 const el=sel=>$(sel,panel),elPlay=el("[data-turn=play]"),slider=el("input");
 const deg=Math.PI/180,animOK=!matchMedia("(prefers-reduced-motion: reduce)").matches;
 const baseX=350,baseY=205,xpos=t=>24+627*t/180;
 let xy=[],dots=[],arc,scale,theta=0,peak,small,all,high,flat,frame=0,started=false,pausedAt=0;
 const variance=t=>ss(xy.map(([x,y])=>x*Math.cos(t*deg)+y*Math.sin(t*deg)))/(xy.length-1);
 const set=(node,attrs)=>{for(const [k,v] of Object.entries(attrs))node.setAttribute(k,v);};
 function render(t){
  if(!xy.length)return;
  theta=t;
  const c=Math.cos(t*deg),d=Math.sin(t*deg),v=variance(t),scores=xy.map(([x,y])=>x*c+y*d);
  const angle=f(t,1)+"°";
  slider.value=t;slider.setAttribute("aria-valuetext",angle);el("output").textContent=angle;
  set(el(".pca-direction"),{transform:"translate(350 205) rotate("+(-t)+") scale("+Math.min(1,.83/Math.max(1e-6,Math.abs(d)))+" 1)"});
  dots.forEach(([line,point],i)=>{
    const x=baseX+scale*scores[i]*c,y=baseY-scale*scores[i]*d;
    set(line,{x2:x,y2:y});set(point,{cx:x,cy:y});
  });
  el(".pca-metric strong").textContent=f(v,5);
  el(".pca-metric span").textContent="占两属总方差 "+pct(v/all,2);
  el(".pc-calc").textContent="样本方差 = Σ tᵢ² ÷ (6 − 1) ≈ "+f(ss(scores),5)+" ÷ 5";
  const x=xpos(t),y=arc(v);
  set(el(".pc-current"),{cx:x,cy:y});set(el(".pc-pointer"),{x1:x,x2:x,y1:y});
  for(const k of ["min","max"]){
   const near=Math.abs(t-(k==="max"?peak:small));
   el('[data-turn="'+k+'"]').setAttribute("aria-pressed",String(!flat&&Math.min(near,180-near)<.055));
  }
 }
 function pause(){
  if(frame)cancelAnimationFrame(frame);frame=0;
  elPlay.textContent=pausedAt?"继续旋转":"播放旋转";
 }
 function halt(){pausedAt=0;pause();}
 function play(){
  if(!xy.length||panel.hidden)return;
  if(frame){pause();return;}
  const start=performance.now()-pausedAt;
  elPlay.textContent="暂停";
  function tick(now){
   if(!s.classList.contains("present")||panel.hidden||document.hidden||Reveal.isOverview()){halt();return;}
   const ms=Math.max(0,now-start);
   pausedAt=ms;
   // Scan a half turn. Opposite directions have identical projection variance.
   if(ms>=10500){halt();render(peak);elPlay.textContent="重播旋转";return;}
   const a=ms/8500,back=Math.min(1,Math.max(0,(ms-8500)/2000));
   render(a<1?180*a:180+(peak-180)*(1-Math.cos(Math.PI*back))/2);
   frame=requestAnimationFrame(tick);
  }
  frame=requestAnimationFrame(tick);
 }
 function init(){
  halt();
  const rows=data.taxa.slice(1);
  let rel;
  try{rel=ab(rows);}catch(e){if(e instanceof RangeError)rel=[];else throw e;}
  const u=center(col(rel,0)),v=center(col(rel,1));
  xy=u.map((x,i)=>[x,v[i]]);
  const xx=ss(u)/5,yy=ss(v)/5,uv=dot(u,v)/5;
  all=xx+yy;
  const zero=!xy.length||all<1e-15;
  $(".pca-columns",panel).hidden=zero;
  const conclusion=el(".fig-take span");
  if(zero){
   xy=[];conclusion.textContent="甲、乙比例没有可比较的变异或样本总量为零。可在四属演算表中还原数据。";return;
  }
  flat=Math.hypot(xx-yy,2*uv)<all*1e-12;
  peak=flat?0:(Math.atan2(2*uv,xx-yy)/(2*deg)+180)%180;
  small=(peak+90)%180;
  high=variance(peak);arc=v=>120-89*v/high;
  scale=177/Math.max(...xy.map(([x,y])=>Math.hypot(x,y)));
  const path=Array.from({length:181},(_,t)=>(t?"L":"M")+f(xpos(t),2)+" "+f(arc(variance(t)),2)).join("");
  set(el(".pc-line"),{d:path});set(el(".pc-area"),{d:path+"L651 120H24Z"});
  set(el(".pc-peak"),{transform:"translate("+xpos(peak)+" 31)",visibility:flat?"hidden":"visible"});
  const label=el(".pc-peak text");
  label.textContent="峰值 "+f(peak,1)+"°";
  set(label,{"text-anchor":peak>148?"end":peak<30?"start":"middle"});
  el(".pca-raw").innerHTML=xy.map(([x,y],i)=>`<circle cx="${baseX+x*scale}" cy="${baseY-y*scale}" r="6.6" fill="#1c5982" stroke="white" stroke-width="1.5"><title>${samples[i]}　甲属 ${pct(rel[i][0])}，乙属 ${pct(rel[i][1])}</title></circle>`).join("");
  el(".pca-guides").innerHTML=xy.map(([x,y])=>`<line x1="${baseX+x*scale}" y1="${baseY-y*scale}" stroke="#9a7960" stroke-width="1.9" stroke-dasharray="5 4"/>`).join("");
  el(".pca-casts").innerHTML=xy.map((_,i)=>`<circle r="7.7" fill="none" stroke="#b9431f" stroke-width="2.8"><title>${samples[i]} 的投影</title></circle>`).join("");
  dots=xy.map((_,i)=>[el(".pca-guides").children[i],el(".pca-casts").children[i]]);
  conclusion.textContent=flat?"各方向的投影方差相同，没有唯一的最大方差方向。":
    "把六个点投到一条线上时，"+f(peak,1)+"° 保留的变异最多，占两属总方差的 "+pct(high/all)+"。垂直的 "+f(small,1)+"° 方向保留的最少。";
  render(theta);
 }
 function enter(){
  if(!s.classList.contains("present")||panel.hidden||document.hidden){halt();return;}
  init();
  if(!started&&animOK&&!Reveal.isOverview()&&xy.length){started=true;play();}
 }
 slider.addEventListener("input",()=>{halt();render(+slider.value);});
 slider.addEventListener("pointerdown",halt);
 panel.addEventListener("click",e=>{
  const b=e.target.closest("[data-turn]");if(!b)return;
  if(b.dataset.turn==="play")play();else{halt();render(b.dataset.turn==="max"?peak:small);}
 });
 o.pauseFigure=halt;o.renderFigure=init;
 Reveal.on("slidechanged",enter);
 Reveal.on("ready",enter);
 Reveal.on("overviewshown",halt);
 document.addEventListener("visibilitychange",()=>{if(document.hidden)halt();});
 init();
}

for(const o of labs){calculate(o);bind(o);}
setupMethods();
setupLda();
setupPca();
document.addEventListener("visibilitychange",()=>{if(document.hidden)labs.forEach(stop);});
Reveal.on("slidechanged",()=>labs.forEach(o=>{if(o.timer)stop(o);}));
Reveal.on("overviewshown",()=>labs.forEach(stop));
})();
