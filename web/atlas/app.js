/* Offline, dependency-free explorer. Only explicit index edges are drawn. */
(() => {
  'use strict';
  const D = window.ATLAS_DATA;
  const $ = id => document.getElementById(id);
  const esc = v => String(v ?? '').replace(/[&<>"']/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
  const fmt = v => Number(v).toLocaleString('en-US');
  const groups = [
    {name:'条件与逻辑', color:'#eab07b', light:'#a55a25', kinds:['reverse','rule','atom','candidate','selected','hypothesis','handoff']},
    {name:'知识与推导', color:'#a8d6ba', light:'#397b56', kinds:['knowledge','survey','kg','proof','note','memo','card','construction','fork','document','equality','law']},
    {name:'实验与读数', color:'#7fb7ca', light:'#377c94', kinds:['experiment','coord','certificate','reading','archive']},
    {name:'判断与交接', color:'#b6a5d3', light:'#7f5d9e', kinds:['il','bus','event','project']},
    {name:'操作与程序', color:'#d1c781', light:'#8a781e', kinds:['instrument','procedure','term','interface','method']},
    {name:'文献与前例', color:'#91a6b3', light:'#526c7f', kinds:['paper','work','reference','source']},
    {name:'上游研究', color:'#d0999f', light:'#a05462', kinds:['upstream','upstream-folder','upstream-track','finding']},
    {name:'对手与约束', color:'#e27f6c', light:'#b74932', kinds:['world','adversary','fiber']}
  ];
  const kindNames = {reverse:'充分条件',rule:'逻辑规则',atom:'前提',candidate:'当前最小待补集合',selected:'历史精选',knowledge:'知识',survey:'调研',kg:'研究记录',proof:'推导文档',note:'笔记',memo:'对象笔记',card:'想法卡',construction:'构造',fork:'分支',document:'最新轮次文档',experiment:'实验',coord:'坐标读数',certificate:'有限证书',il:'判断与下注',bus:'研究总线',project:'研究任务',paper:'阅读卡',work:'文献实体',reference:'引用定位',source:'来源',instrument:'工具',procedure:'可复用程序',term:'机器语言项',world:'对手世界',adversary:'标准对手',upstream:'上游条目','upstream-track':'上游研究轨'};
  const statuses = {o:'开放',n:'参数缺口 / 已提出',c:'条件已知',k:'已知',x:'已关闭',e:'等价于目标'};
  const gradeCode = {i:'灵感',n:'数值',d:'推过',p:'证过'};
  const kindGroup = new Map(groups.flatMap((g,i) => g.kinds.map(k => [k,i])));
  const nodes = D.nodes;
  const byId = new Map(nodes.map(n => [n.id,n]));
  const adjacent = new Map(nodes.map(n => [n.id,[]]));
  D.edges.forEach(e => {adjacent.get(e[0]).push({id:e[2],rel:e[1],out:true});adjacent.get(e[2]).push({id:e[0],rel:e[1],out:false});});
  const edgePairs = D.edges.map(e => ({a:byId.get(e[0]),b:byId.get(e[2]),rel:e[1]}));
  const isObj = x => x && typeof x === 'object' && !Array.isArray(x);
  const plain = x => String(x ?? '').replace(/^#+\s*/gm,'').replace(/\[([^\]]+)\]\([^)]+\)/g,'$1').replace(/\*\*/g,'').replace(/`/g,'');
  function grade(n) {
    const b = n.body;
    if (isObj(b) && ['灵感','数值','推过','证过'].includes(b.grade)) return b.grade;
    if (isObj(b) && gradeCode[b.g]) return gradeCode[b.g];
    const m = (isObj(b) ? b.statement || b.claim || '' : typeof b==='string' ? b : '').match(/(?:\[|【)(灵感|数值|推过|证过)/);
    return m ? m[1] : '未标级';
  }
  nodes.forEach(n => {n.group=kindGroup.get(n.kind) ?? 1;n.grade=grade(n);n.degree=adjacent.get(n.id).length;n.search=(n.id+' '+n.title+' '+JSON.stringify(n.body)).toLowerCase();});
  const rankIds = new Set(D.rankings.paths.flatMap(p=>p.nodes));
  const tree = nodes.filter(n=>n.kind==='reverse');
  const treeChildren = new Map(tree.map(n=>[n.id,[]]));
  tree.forEach(n=>n.body.parents.forEach(p=>treeChildren.get('rev:'+p)?.push(n.id)));
  const treeEdges = tree.flatMap(n=>n.body.parents.map(p=>({a:n,b:byId.get('rev:'+p),rel:'parent'})));
  const depthMap = new Map([['rev:R0',0]]), branchMap=new Map(), primaryParent=new Map();
  const first = treeChildren.get('rev:R0') || [];
  first.forEach((id,i)=>branchMap.set(id,i));
  let queue=['rev:R0'];
  for(let i=0;i<queue.length;i++) {
    const id=queue[i],d=depthMap.get(id);
    (treeChildren.get(id)||[]).forEach(child=>{if(!depthMap.has(child)){depthMap.set(child,d+1);primaryParent.set(child,id);if(d>0)branchMap.set(child,branchMap.get(id)??0);queue.push(child);}});
  }
  const detachedDepth=Math.max(...depthMap.values())+1;
  const detached=tree.filter(n=>!depthMap.has(n.id));
  detached.forEach(n=>depthMap.set(n.id,detachedDepth));
  const state = {view:'graph', layers:new Set(groups.map((_,i)=>i)),grade:'',query:'',selected:null,focus:null,path:null,depth:3,status:'',ancestors:false,limit:60,zoom:1,tx:0,ty:0};
  let filtered=[], visibleEdges=[], visibleSet=new Set(), hover=null, frame=null, w=0,h=0,baseFit=1;
  const canvas=$('map'),ctx=canvas.getContext('2d');
  let light=false;
  try { light=localStorage.getItem('goldbach-atlas-theme')==='light'; } catch {}
  document.documentElement.dataset.theme=light?'light':'dark';
  const palette=()=>({text:getComputedStyle(document.documentElement).getPropertyValue('--text').trim(),muted:getComputedStyle(document.documentElement).getPropertyValue('--muted').trim(),line:getComputedStyle(document.documentElement).getPropertyValue('--line').trim(),bg:getComputedStyle(document.documentElement).getPropertyValue('--map').trim(),accent:getComputedStyle(document.documentElement).getPropertyValue('--accent').trim()});
  const color=n=>light?groups[n.group].light:groups[n.group].color;
  function treeColor(n){return ({o:light?'#a55a25':'#eab07b',n:light?'#7f5d9e':'#b6a5d3',c:light?'#377c94':'#7fb7ca',k:light?'#397b56':'#a8d6ba',x:light?'#b74932':'#e27f6c',e:light?'#526c7f':'#91a6b3'})[n.body.st]||color(n);}
  function sourceURL(path){if(/^https?:\/\//.test(path))return path;return '../../'+path;}
  function sourceLink(path,label){return `<a class="source-link" data-source="${esc(path)}" href="${esc(sourceURL(path))}" target="_blank" rel="noopener">↗ ${esc(label||path)}</a>`;}
  function setHash(value){history.replaceState(null,'','#'+value);}
  function toast(msg){$('toast').textContent=msg;$('toast').hidden=false;clearTimeout(toast.timer);toast.timer=setTimeout(()=>$('toast').hidden=true,2400);}
  async function copy(text){try{await navigator.clipboard.writeText(text);toast('已复制');}catch{const t=document.createElement('textarea');t.value=text;document.body.append(t);t.select();const ok=document.execCommand('copy');t.remove();toast(ok?'已复制':'复制未完成，请从原文中选取');}}
  function download(value,name){const blob=new Blob([JSON.stringify(value,null,2)],{type:'application/json;charset=utf-8'}),url=URL.createObjectURL(blob),a=document.createElement('a');a.href=url;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(url),1000);}
  function cleanExport(){return {meta:D.meta,nodes:nodes.map(({id,kind,title,body,path})=>({id,kind,title,body,path})),edges:D.edges,rankings:D.rankings,cuts:D.cuts,observe:D.observe,agenda:D.agenda,manifest:D.manifest,files:D.files};}
  function clusterLayout() {
    const centers=[[-380,-270],[-30,-400],[340,-280],[440,35],[280,330],[-80,320],[-400,210],[-430,-30]];
    groups.forEach((g,i)=>{
      const members=nodes.filter(n=>n.group===i).sort((a,b)=>b.degree-a.degree||a.id.localeCompare(b.id));
      g.cx=centers[i][0];g.cy=centers[i][1];g.radius=Math.min(173,82+Math.sqrt(members.length)*1.45);g.count=members.length;
      members.forEach((n,j)=>{const r=g.radius*Math.sqrt((j+.5)/members.length),a=j*2.3999632297;n.gx=g.cx+r*Math.cos(a);n.gy=g.cy+r*Math.sin(a);});
    });
    const children=new Map(tree.map(n=>[n.id,[]]));
    primaryParent.forEach((parent,child)=>children.get(parent).push(child));
    const weight=new Map();
    function weigh(id){const kids=children.get(id),v=kids.length?kids.reduce((sum,k)=>sum+weigh(k),0):1;weight.set(id,v);return v;}
    weigh('rev:R0');
    function place(id,start,end){const n=byId.get(id),r=depthMap.get(id)*180,a=(start+end)/2;n.treeX=r*Math.cos(a);n.treeY=r*Math.sin(a);let at=start;for(const child of children.get(id)){const next=at+(end-start)*weight.get(child)/weight.get(id);place(child,at,next);at=next;}}
    place('rev:R0',-Math.PI/2,Math.PI*1.5);
    detached.forEach((n,i)=>{const a=Math.PI*2*i/detached.length,r=detachedDepth*180;n.treeX=r*Math.cos(a);n.treeY=r*Math.sin(a);});
  }
  clusterLayout();
  function ancestors(id){const found=new Set();const q=[id];for(let i=0;i<q.length;i++){if(found.has(q[i]))continue;found.add(q[i]);(byId.get(q[i])?.body?.parents||[]).forEach(p=>q.push('rev:'+p));}return found;}
  function updateGraph(fit=true) {
    const istree=state.view==='tree';
    let pool=istree?tree:nodes;
    let scoped=null;
    if(istree&&state.ancestors&&state.selected)scoped=ancestors(state.selected);
    else if(!istree&&state.focus){scoped=new Set([state.focus,...adjacent.get(state.focus).map(e=>e.id)]);}
    else if(!istree&&state.path){scoped=new Set(D.rankings.paths[state.path-1].nodes);}
    filtered=pool.filter(n=>(!scoped||scoped.has(n.id))&&
      (istree?(depthMap.get(n.id)<=state.depth||!!scoped)&&(!state.status||n.body.st===state.status||n.id==='rev:R0'):state.layers.has(n.group))&&
      (!state.grade||n.grade===state.grade)&&(!state.query||n.search.includes(state.query)));
    visibleSet=new Set(filtered.map(n=>n.id));
    visibleEdges=(istree?treeEdges:edgePairs).filter(e=>visibleSet.has(e.a.id)&&visibleSet.has(e.b.id));
    filtered.forEach(n=>{n.x=istree?n.treeX:n.gx;n.y=istree?n.treeY:n.gy;});
    if(!istree&&(state.focus||state.path)){
      filtered.sort((a,b)=>b.degree-a.degree||a.id.localeCompare(b.id));
      filtered.forEach((n,i)=>{const r=filtered.length<12?180:Math.min(360,90+filtered.length*2),a=2*Math.PI*i/filtered.length-Math.PI/2;n.x=r*Math.cos(a);n.y=r*Math.sin(a);if(state.focus&&n.id===state.focus){n.x=0;n.y=0;}});
    }
    $('visible-count').textContent=`${fmt(filtered.length)} 节点 / ${fmt(visibleEdges.length)} 关系`;
    $('map-title').textContent=istree?`充分条件树 · 第 ${D.meta.tree_round} 轮`:state.focus?'节点邻域 · '+state.focus:state.path?'路径 '+String(state.path).padStart(2,'0')+' · 证据子图':'全量知识网络';
    $('map-hint').textContent=istree?'子条件 → 父命题 · 方形 AND · 圆形 OR · 菱形根 · 滚轮缩放':'滚轮缩放 · 拖动平移 · 点击看原文 · 双击展开邻域';
    $('empty-map').hidden=filtered.length>0;
    renderResults();
    if(fit)fitGraph();else scheduleDraw();
  }
  function renderResults(){
    const ordered=[...filtered].sort((a,b)=>{
      if(state.query){const q=state.query,sa=(a.id.toLowerCase()===q?10:0)+(a.id.toLowerCase().includes(q)?3:0),sb=(b.id.toLowerCase()===q?10:0)+(b.id.toLowerCase().includes(q)?3:0);if(sa!==sb)return sb-sa;}
      if(state.view==='tree')return depthMap.get(a.id)-depthMap.get(b.id)||b.degree-a.degree;
      return Number(rankIds.has(b.id))-Number(rankIds.has(a.id))||b.degree-a.degree;
    });
    $('result-count').textContent=fmt(ordered.length);
    $('results').innerHTML=ordered.slice(0,state.limit).map(n=>`<button class="result" data-node="${esc(n.id)}" aria-pressed="${state.selected===n.id}"><strong>${esc(n.id)}</strong><span>${esc(plain(n.title))}</span></button>`).join('')||'<p class="empty-results">没有匹配的节点。试试“同一 q”“MKcarry”或“反例”。</p>';
    $('more-results').hidden=ordered.length<=state.limit;
  }
  function scheduleDraw(){if(!frame)frame=requestAnimationFrame(()=>{frame=null;draw();});}
  function resize(){const rect=$('canvas-wrap').getBoundingClientRect();if(rect.width<1)return;w=rect.width;h=rect.height;const dpr=Math.min(window.devicePixelRatio||1,2);canvas.width=Math.round(w*dpr);canvas.height=Math.round(h*dpr);ctx.setTransform(dpr,0,0,dpr,0,0);fitGraph();}
  function fitGraph(){
    if(!w||!h)return;
    if(!filtered.length){scheduleDraw();return;}
    let xmin=Infinity,xmax=-Infinity,ymin=Infinity,ymax=-Infinity;
    filtered.forEach(n=>{xmin=Math.min(xmin,n.x);xmax=Math.max(xmax,n.x);ymin=Math.min(ymin,n.y);ymax=Math.max(ymax,n.y);});
    const padding=state.view==='tree'?75:60;
    baseFit=Math.min((w-padding)/Math.max(120,xmax-xmin),(h-padding)/Math.max(120,ymax-ymin));
    state.zoom=baseFit;state.tx=w/2-(xmin+xmax)/2*state.zoom;state.ty=h/2-(ymin+ymax)/2*state.zoom;scheduleDraw();
  }
  function draw(){
    const p=palette(),s=state.zoom,treeMode=state.view==='tree',cx=n=>n.x*s+state.tx,cy=n=>n.y*s+state.ty;
    ctx.clearRect(0,0,w,h);ctx.fillStyle=p.bg;ctx.fillRect(0,0,w,h);
    ctx.fillStyle=p.line;for(let x=state.tx%24;x<w;x+=24)for(let y=state.ty%24;y<h;y+=24){ctx.globalAlpha=.35;ctx.fillRect(x,y,1,1);}ctx.globalAlpha=1;
    const selected=state.selected,neighbors=selected&&visibleSet.has(selected)?new Set([selected,...adjacent.get(selected).map(x=>x.id)]):null;
    const labelRects=[];
    const dense=filtered.length>700;
    ctx.lineWidth=.55;
    ctx.strokeStyle=p.muted;
    ctx.globalAlpha=dense?.045:.2;
    ctx.beginPath();visibleEdges.forEach(e=>{ctx.moveTo(cx(e.a),cy(e.a));ctx.lineTo(cx(e.b),cy(e.b));});ctx.stroke();
    if(treeMode){
      ctx.globalAlpha=.5;
      visibleEdges.forEach(e=>{const x=cx(e.b),y=cy(e.b),ax=cx(e.a),ay=cy(e.a),a=Math.atan2(y-ay,x-ax),off=7;ctx.beginPath();ctx.moveTo(x-Math.cos(a)*off,y-Math.sin(a)*off);ctx.lineTo(x-Math.cos(a-.4)*(off+4),y-Math.sin(a-.4)*(off+4));ctx.lineTo(x-Math.cos(a+.4)*(off+4),y-Math.sin(a+.4)*(off+4));ctx.closePath();ctx.fillStyle=p.muted;ctx.fill();});
    }
    if(selected){ctx.globalAlpha=.65;ctx.strokeStyle=p.accent;ctx.lineWidth=1;ctx.beginPath();visibleEdges.filter(e=>e.a.id===selected||e.b.id===selected).forEach(e=>{ctx.moveTo(cx(e.a),cy(e.a));ctx.lineTo(cx(e.b),cy(e.b));});ctx.stroke();}
    for(const n of filtered){
      const x=cx(n),y=cy(n);if(x< -25||x>w+25||y< -25||y>h+25)continue;
      const on=n.id===selected||n.id===hover,r=on?6:treeMode?Math.max(3,Math.min(6,4*s)):(dense?Math.max(1,Math.min(3.2,(1.3+Math.log1p(n.degree)*.3)*Math.sqrt(s))):4);
      ctx.globalAlpha=neighbors&&!neighbors.has(n.id)?.2:dense?.65:1;ctx.fillStyle=treeMode?treeColor(n):color(n);ctx.beginPath();
      if(treeMode&&n.body.kind==='A')ctx.rect(x-r,y-r,r*2,r*2);
      else if(treeMode&&n.body.kind==='R'){ctx.moveTo(x,y-r*2);ctx.lineTo(x+r*2,y);ctx.lineTo(x,y+r*2);ctx.lineTo(x-r*2,y);ctx.closePath();}
      else ctx.arc(x,y,r,0,Math.PI*2);ctx.fill();
      if(on){ctx.globalAlpha=1;ctx.strokeStyle=p.text;ctx.lineWidth=1;ctx.beginPath();ctx.arc(x,y,r+4,0,Math.PI*2);ctx.stroke();}
      const keyTreeLabel=treeMode&&(n.id==='rev:R0'||depthMap.get(n.id)===1&&(s>.45||rankIds.has(n.id)));
      if(on||!dense&&(filtered.length<22||s>1.4||keyTreeLabel)){
        ctx.globalAlpha=1;ctx.font=`${on?11:10}px -apple-system,BlinkMacSystemFont,sans-serif`;
        const label=n.id.replace('rev:',''),tw=ctx.measureText(label).width,box=[x+r+4,y-9,tw+6,16];
        if(on||!labelRects.some(b=>box[0]<b[0]+b[2]+2&&box[0]+box[2]+2>b[0]&&box[1]<b[1]+b[3]+2&&box[1]+box[3]+2>b[1])){
          labelRects.push(box);ctx.fillStyle=p.bg;ctx.fillRect(...box);ctx.fillStyle=on?p.accent:p.text;ctx.fillText(label,x+r+7,y+3);
        }
      }
    }
    if(!treeMode&&!state.focus&&!state.path&&!state.query){
      for(const [i,g] of groups.entries()){if(!state.layers.has(i))continue;const x=g.cx*s+state.tx,y=(g.cy-g.radius-15)*s+state.ty;ctx.globalAlpha=1;ctx.font='11px -apple-system,BlinkMacSystemFont,sans-serif';const txt=`${g.name}  ${fmt(g.count)}`,tw=ctx.measureText(txt).width;ctx.fillStyle=p.bg;ctx.fillRect(x-tw/2-6,y-13,tw+12,21);ctx.fillStyle=light?g.light:g.color;ctx.textAlign='center';ctx.fillText(txt,x,y+1);ctx.textAlign='left';}
    }
    if(treeMode&&!state.query){ctx.globalAlpha=.55;ctx.font='9px monospace';ctx.fillStyle=p.muted;ctx.fillText('CHILD → PARENT   /   AND □   OR ○',14,18);}
    ctx.globalAlpha=1;$('zoom-value').textContent=Math.round(state.zoom/baseFit*100)+'%';
  }
  function pick(px,py){let best=null,d=100;for(const n of filtered){const dx=n.x*state.zoom+state.tx-px,dy=n.y*state.zoom+state.ty-py,dist=dx*dx+dy*dy;if(dist<d){best=n;d=dist;}}return best;}
  function zoomAt(factor,x=w/2,y=h/2){const z=Math.max(baseFit*.25,Math.min(baseFit*40,state.zoom*factor)),r=z/state.zoom;state.tx=x+(state.tx-x)*r;state.ty=y+(state.ty-y)*r;state.zoom=z;scheduleDraw();}
  let drag=null;
  canvas.addEventListener('pointerdown',e=>{drag={x:e.offsetX,y:e.offsetY,tx:state.tx,ty:state.ty,moved:false,id:e.pointerId};canvas.setPointerCapture(e.pointerId);});
  canvas.addEventListener('pointermove',e=>{
    if(drag){const dx=e.offsetX-drag.x,dy=e.offsetY-drag.y;if(Math.abs(dx)+Math.abs(dy)>4)drag.moved=true;state.tx=drag.tx+dx;state.ty=drag.ty+dy;$('tooltip').hidden=true;scheduleDraw();return;}
    const n=pick(e.offsetX,e.offsetY);if(hover!==n?.id){hover=n?.id;scheduleDraw();}canvas.style.cursor=n?'pointer':'grab';
    if(n){$('tooltip').hidden=false;$('tooltip').innerHTML=`<strong>${esc(n.id)}</strong><br>${esc(plain(n.title).slice(0,140))}<br><span class="muted">${esc(kindNames[n.kind]||n.kind)} · ${esc(n.grade)}</span>`;const tw=Math.min(260,w-20);$('tooltip').style.maxWidth=tw+'px';$('tooltip').style.left=Math.min(e.offsetX+14,w-tw-10)+'px';$('tooltip').style.top=Math.max(4,Math.min(e.offsetY+16,h-125))+'px';}else $('tooltip').hidden=true;
  });
  canvas.addEventListener('pointerup',e=>{if(drag&&!drag.moved){const n=pick(e.offsetX,e.offsetY);if(n)selectNode(n.id);}drag=null;});
  canvas.addEventListener('pointercancel',()=>drag=null);
  canvas.addEventListener('pointerleave',()=>{hover=null;$('tooltip').hidden=true;scheduleDraw();});
  canvas.addEventListener('dblclick',e=>{const n=pick(e.offsetX,e.offsetY);if(n)focusNode(n.id);});
  canvas.addEventListener('wheel',e=>{e.preventDefault();zoomAt(Math.exp(-e.deltaY*.0015),e.offsetX,e.offsetY);},{passive:false});
  function describe(n){const b=n.body;if(isObj(b))return b.statement||b.stmt||b.claim||b.question||b.definition||b.description||b.say||b.form||n.title;return typeof b==='string'?plain(b).slice(0,950):n.title;}
  function renderDetail(){
    if(!state.selected){
      $('detail').innerHTML=`<div class="eyebrow">RESEARCH COMPASS</div><h2>下一步，读到什么<br>才会改变答案？</h2><p>从全局关系进入一个对象，再沿来源、纠正与反例追到真实缺口。</p><div class="detail-note">当前树有 ${D.meta.cuts} 组最小待补条件。最高复用的 MKcenter 出现在 7 组中。</div><h3>优先探索</h3>${D.rankings.paths.slice(0,3).map(p=>`<button class="suggestion" data-path="${p.rank}"><span class="mini-arrow">↗</span><small>0${p.rank} / ${p.tier}</small><strong>${esc(p.title)}</strong></button>`).join('')}<h3>阅读入口</h3><button class="connection" data-node="rev:R0"><span>rev:R0</span><small>从根命题展开全部充分条件</small></button><button class="connection" data-node="world:MF"><span>world:MF</span><small>现有筛法无法区分的无标记奇偶世界</small></button><p class="small">侧栏可搜索完整原文。所有节点均保留来源，历史失败与纠正也在图中。</p>`;return;
    }
    const n=byId.get(state.selected),conns=adjacent.get(n.id),b=n.body;
    const s=n.kind==='reverse'?statuses[b.st]||b.st:'';
    const logic=n.kind==='reverse'?({R:'根命题',A:'AND · 所有子条件',O:'OR · 任一子条件',L:'叶条件'})[b.kind]:'';
    const paths=D.rankings.paths.filter(p=>p.nodes.includes(n.id));
    const structured=isObj(b)?['question','success','stop','reopen','gap','boundary','next','scope','borrow','locator','relation','adv'].filter(k=>b[k]):[];
    const fieldLabels={question:'问题',success:'成功信号',stop:'停止条件',reopen:'重开条件',gap:'缺口',boundary:'适用边界',next:'下一步',scope:'条件与范围',borrow:'复用内容',locator:'原文定位',relation:'前例关系',adv:'对手状态'};
    $('detail').innerHTML=`<div class="eyebrow">${esc(kindNames[n.kind]||n.kind)}</div><div class="detail-id">${esc(n.id)}</div><h2>${esc(plain(n.title))}</h2><div class="badges"><span class="pill accent">${esc(n.grade)}</span>${s?`<span class="pill">${esc(s)}</span>`:''}${logic?`<span class="pill">${esc(logic)}</span>`:''}</div><p>${esc(plain(describe(n)))}</p><div class="detail-actions"><button data-focus="${esc(n.id)}">展开邻域 ↗</button><button data-copy="${esc(n.id)}">复制编号</button>${n.kind==='reverse'?`<button data-ancestors="${esc(n.id)}">追到根命题</button>`:''}<button id="clear-selection">取消选择</button></div>${structured.map(k=>`<h3>${fieldLabels[k]}</h3><p>${esc(typeof b[k]==='string'?b[k]:JSON.stringify(b[k]))}</p>`).join('')}<h3>原始来源</h3>${sourceLink(n.path)}${paths.length?`<h3>出现在推荐路径</h3>${paths.map(p=>`<button class="connection" data-path="${p.rank}">${String(p.rank).padStart(2,'0')} · ${esc(p.title)}</button>`).join('')}`:''}<h3>直接关系 · ${fmt(conns.length)}</h3><div>${conns.slice(0,70).map(e=>`<button class="connection" data-node="${esc(e.id)}"><span>${esc(e.id)}</span><small>${e.out?'→':'←'} ${esc(e.rel)} · ${esc(plain(byId.get(e.id).title).slice(0,90))}</small></button>`).join('')||'<p class="small">该记录在当前索引中没有直接关系。</p>'}</div>${conns.length>70?`<details><summary>其余 ${conns.length-70} 条关系</summary>${conns.slice(70).map(e=>`<button class="connection" data-node="${esc(e.id)}"><span>${esc(e.id)}</span><small>${e.out?'→':'←'} ${esc(e.rel)}</small></button>`).join('')}</details>`:''}<details><summary>完整原始记录</summary><pre>${esc(typeof b==='string'?b:JSON.stringify(b,null,2))}</pre><button class="text-btn" data-raw="${esc(n.id)}">复制原始记录</button></details>`;
  }
  function selectNode(id){
    if(!byId.has(id))return;
    state.selected=id;setHash('node='+encodeURIComponent(id));renderDetail();renderResults();scheduleDraw();
  }
  function focusNode(id){state.focus=id;state.path=null;state.query='';state.grade='';state.layers=new Set(groups.map((_,i)=>i));$('search').value='';$('grade').value='';setView('graph',false);renderLayers();state.selected=id;updateGraph();renderDetail();setHash('focus='+encodeURIComponent(id));}
  function setView(view,hash=true){
    state.view=view;document.querySelectorAll('[data-view]').forEach(b=>{if(b.dataset.view===view)b.setAttribute('aria-current','page');else b.removeAttribute('aria-current');});
    $('explorer').hidden=!['graph','tree'].includes(view);$('paths-page').hidden=view!=='paths';$('about-page').hidden=view!=='about';
    $('filter-block').hidden=view==='tree';$('tree-block').hidden=view!=='tree';
    if(['graph','tree'].includes(view)){if(view==='tree'){state.focus=null;state.path=null;state.grade='';$('grade').value='';if(state.selected&&byId.get(state.selected).kind!=='reverse')state.selected=null;}state.limit=60;updateGraph(false);requestAnimationFrame(resize);renderDetail();}
    if(hash)setHash(view);
  }
  function renderLayers(){
    $('layers').innerHTML=groups.map((g,i)=>`<button class="layer" data-layer="${i}" aria-pressed="${state.layers.has(i)}" style="--color:${light?g.light:g.color}"><span class="dot"></span><span>${g.name}</span><span class="count">${fmt(g.count)}</span></button>`).join('');
  }
  function showPath(rank){setView('paths');setHash('path='+rank);requestAnimationFrame(()=>$('path-'+rank)?.scrollIntoView({behavior:'instant',block:'start'}));}
  function pathGraph(rank){state.path=rank;state.focus=null;state.query='';state.grade='';state.layers=new Set(groups.map((_,i)=>i));$('search').value='';$('grade').value='';state.selected=D.rankings.paths[rank-1].nodes[0];setView('graph');renderLayers();updateGraph();renderDetail();setHash('path-graph='+rank);toast('仅绘制这些证据节点之间已登记的关系');}
  function renderPaths(){
    $('path-thesis').textContent=D.rankings.thesis;$('allocation').textContent=D.rankings.allocation;$('ranking-method').textContent=D.rankings.method;
    $('path-list').innerHTML=D.rankings.paths.map(p=>`<article class="path-card" id="path-${p.rank}"><div class="path-card-head"><span class="rank-number">${String(p.rank).padStart(2,'0')}</span><div><div class="eyebrow">${esc(p.tier)} / ${esc(p.short)}</div><h2>${esc(p.title)}</h2><p>${esc(p.idea)}</p></div></div><div class="path-body"><div class="formula">${esc(p.formula)}</div><h3>为什么选它</h3><p>${esc(p.why)}</p><h3>已有证据</h3><ul>${p.evidence.map(e=>`<li>${esc(e)}</li>`).join('')}</ul><h3>真正缺口</h3><p>${esc(p.gap)}</p><h3>下一次实验</h3><p>${esc(p.next)}</p><div class="node-chips">${p.nodes.map(id=>`<button class="node-chip" data-jump="${esc(id)}">${esc(id)}</button>`).join('')}</div><details><summary>对照、判别信号与复现</summary><h3>对照</h3><p>${esc(p.controls)}</p><h3>判别信号</h3><p>${esc(p.decision)}</p><h3>复现入口</h3><div class="replay"><code>${esc(p.replay)}</code><button data-copy="${esc(p.replay)}">复制</button></div><h3>来源</h3>${p.sources.map(s=>sourceLink(s)).join('')}</details></div><div class="path-bottom"><span class="muted">${esc(p.grade)} · 建议路径 ${String(p.rank).padStart(2,'0')}</span><button data-path-graph="${p.rank}">在图中看证据 ↗</button></div></article>`).join('');
    $('deprioritized').innerHTML=D.rankings.deprioritized.map(p=>`<div><h3>${esc(p.name)}</h3><p>${esc(p.why)}</p>${sourceLink(p.source)}</div>`).join('');
  }
  function renderAbout(){
    $('metadata').innerHTML=[['快照时间',D.meta.built_at.replace('T',' ')],['时区',D.meta.timezone],['版本',D.meta.revision.slice(0,12)],['工作区',D.meta.dirty?'含本地未提交研究':'提交快照'],['索引覆盖',`${fmt(D.meta.base_nodes)} 原索引节点 + ${D.meta.nodes-D.meta.base_nodes} 最新文档`],['关系',fmt(D.meta.edges)],['文件',D.manifest.length],['来源指纹',D.meta.source_hash],['范围',D.meta.scope]].map(([a,b])=>`<dt>${esc(a)}</dt><dd>${esc(b)}</dd>`).join('');
    $('baseline').textContent=D.rankings.baseline;
    const top=[...D.observe.routes.top,...D.observe.bias.unassigned];
    $('bottlenecks').innerHTML=top.map(([id,num])=>`<div class="bar-row"><button data-jump="${esc(id)}">${esc(id)}</button><div class="bar-track"><div class="bar-fill" style="width:${num/7*100}%"></div></div><small>${num} / ${D.meta.cuts}</small></div>`).join('')+'<p>条数表示前提在当前最小路线中的复用。不同路线可能共享前提。SCbase、SCscreen 来自尚未分配的路线。</p>';
    $('active-work').innerHTML=D.agenda.active.map(([host,id,seq])=>`<div class="work-line"><span>[${esc(host)}] ${esc(id)}</span><button class="text-btn" data-jump="bus:${seq}">认领 ${seq} →</button></div>`).join('')+`<p>${D.agenda.due.length} 条待结下注 · 最近自检 bus ${D.agenda.review} · 查看索引与原文可追踪后续变化。</p>`;
    $('manifest').innerHTML=D.manifest.map(m=>`<div class="manifest-row">${sourceLink(m.path)}<span>${fmt(m.bytes)} B</span><code>${m.sha256}</code></div>`).join('');
  }
  document.addEventListener('click',e=>{
    const link=e.target.closest('a[data-source]');
    if(link){const path=link.dataset.source.split('#')[0];if(D.files&&Object.hasOwn(D.files,path)){e.preventDefault();$('source-title').textContent=link.dataset.source;$('source-text').textContent=D.files[path];$('source-dialog').showModal();$('source-text').scrollTop=0;}return;}
    const b=e.target.closest('button');if(!b)return;const d=b.dataset;
    if(d.view){if(d.view==='graph'){state.focus=null;state.path=null;}setView(d.view);}
    else if(d.layer!==undefined){const i=+d.layer;if(state.layers.has(i))state.layers.delete(i);else state.layers.add(i);renderLayers();state.limit=60;updateGraph();}
    else if(d.node)selectNode(d.node);
    else if(d.jump){state.focus=null;state.path=null;state.query='';state.grade='';state.layers=new Set(groups.map((_,i)=>i));$('search').value='';$('grade').value='';setView('graph',false);renderLayers();selectNode(d.jump);updateGraph();$('explorer').scrollIntoView({block:'start'});}
    else if(d.focus)focusNode(d.focus);
    else if(d.ancestors){state.selected=d.ancestors;state.ancestors=true;state.query='';state.grade='';state.status='';$('only-ancestors').checked=true;$('tree-status').value='';$('search').value='';setView('tree');}
    else if(d.copy)copy(d.copy);
    else if(d.raw){const n=byId.get(d.raw);copy(typeof n.body==='string'?n.body:JSON.stringify(n.body,null,2));}
    else if(d.path)showPath(+d.path);
    else if(d.pathGraph)pathGraph(+d.pathGraph);
    else if(b.id==='clear-selection'){state.selected=null;renderDetail();renderResults();scheduleDraw();setHash(state.view);}
  });
  $('search').addEventListener('input',()=>{state.query=$('search').value.trim().toLowerCase();state.limit=60;state.focus=null;state.path=null;clearTimeout(state.searchTimer);state.searchTimer=setTimeout(()=>updateGraph(),130);});
  $('grade').addEventListener('change',()=>{state.grade=$('grade').value;state.limit=60;updateGraph();});
  $('depth').addEventListener('change',()=>{state.depth=+$('depth').value;updateGraph();});
  $('tree-status').addEventListener('change',()=>{state.status=$('tree-status').value;updateGraph();});
  $('only-ancestors').addEventListener('change',()=>{state.ancestors=$('only-ancestors').checked;updateGraph();});
  $('more-results').addEventListener('click',()=>{state.limit+=60;renderResults();});
  $('all-layers').addEventListener('click',()=>{state.layers=new Set(groups.map((_,i)=>i));state.focus=null;state.path=null;renderLayers();updateGraph();});
  $('clear-filters').addEventListener('click',()=>{state.query='';state.grade='';state.status='';state.focus=null;state.path=null;state.layers=new Set(groups.map((_,i)=>i));$('search').value='';$('grade').value='';$('tree-status').value='';renderLayers();updateGraph();});
  $('fit').addEventListener('click',fitGraph);$('zoom-in').addEventListener('click',()=>zoomAt(1.35));$('zoom-out').addEventListener('click',()=>zoomAt(1/1.35));
  $('open-paths').addEventListener('click',()=>setView('paths'));
  $('close-source').addEventListener('click',()=>$('source-dialog').close());
  $('source-dialog').addEventListener('click',e=>{if(e.target===$('source-dialog'))$('source-dialog').close();});
  $('theme').addEventListener('click',()=>{light=!light;document.documentElement.dataset.theme=light?'light':'dark';try{localStorage.setItem('goldbach-atlas-theme',light?'light':'dark');}catch{}$('theme').setAttribute('aria-label',light?'切换深色主题':'切换浅色主题');renderLayers();scheduleDraw();});
  $('download-ranks').addEventListener('click',()=>download(D.rankings,'goldbach-paths-2026-12-15.json'));
  $('download-data').addEventListener('click',()=>download(cleanExport(),'goldbach-atlas.json'));
  document.addEventListener('keydown',e=>{if(e.key==='/'&&!['INPUT','TEXTAREA','SELECT'].includes(document.activeElement.tagName)){e.preventDefault();if(!['tree','graph'].includes(state.view))setView('graph');$('search').focus();}if(e.key==='Escape'){$('tooltip').hidden=true;}});
  $('stats').innerHTML=[[D.meta.nodes,'研究节点'],[D.meta.edges,'显式关系'],[D.meta.tree_nodes,'树节点'],[D.meta.cuts,'最小待补集合']].map(([n,l])=>`<div class="stat"><strong>${fmt(n)}</strong><small>${l}</small></div>`).join('');
  $('snapshot-date').textContent=D.meta.built_at.slice(0,10).replaceAll('-','.');
  $('thesis').textContent=D.rankings.thesis;
  $('footer-hash').textContent=`TREE ${D.meta.tree_round} / SNAPSHOT ${D.meta.source_hash.slice(0,12)}`;
  renderLayers();renderPaths();renderAbout();renderDetail();
  function restoreHash(){const hash=location.hash.slice(1);if(hash.startsWith('node=')){setView('graph',false);selectNode(decodeURIComponent(hash.slice(5)));}else if(hash.startsWith('focus='))focusNode(decodeURIComponent(hash.slice(6)));else if(hash.startsWith('path-graph='))pathGraph(Number(hash.slice(11))||1);else if(hash.startsWith('path='))showPath(Number(hash.slice(5))||1);else setView(['tree','paths','about'].includes(hash)?hash:'graph',false);}
  restoreHash();window.addEventListener('hashchange',restoreHash);
  new ResizeObserver(resize).observe($('canvas-wrap'));
  // Read-only diagnostics for reproducible browser checks.
  window.ATLAS={get visible(){return filtered.map(n=>n.id);},get view(){return state.view;},get selected(){return state.selected;},get counts(){return {nodes:nodes.length,edges:edgePairs.length,tree:tree.length};}};
})();
