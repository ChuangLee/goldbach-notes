/* Browser integration checks using a separate, headless Chrome CDP session.
 * CHROME_DEBUG=http://127.0.0.1:9227 node web/atlas/verify.cjs
 */
const fs = require('node:fs');
const path = require('node:path');
const assert = require('node:assert/strict');
const {setTimeout:delay} = require('node:timers/promises');
(async()=>{
  const endpoint=process.env.CHROME_DEBUG||'http://127.0.0.1:9227';
  const pages=await (await fetch(endpoint+'/json')).json();
  const target=pages.find(p=>p.type==='page');
  const ws=new WebSocket(target.webSocketDebuggerUrl);
  await new Promise((resolve,reject)=>{ws.addEventListener('open',resolve,{once:true});ws.addEventListener('error',reject,{once:true});});
  let seq=0;const pending=new Map(),errors=[],reports=[];
  ws.addEventListener('message',e=>{const p=JSON.parse(e.data);if(p.id){const q=pending.get(p.id);pending.delete(p.id);p.error?q.reject(p.error):q.resolve(p.result);}else if(p.method==='Runtime.exceptionThrown')errors.push(p.params.exceptionDetails);});
  const send=(method,params={})=>new Promise((resolve,reject)=>{const id=++seq;pending.set(id,{resolve,reject});ws.send(JSON.stringify({id,method,params}));});
  const evaluate=async expression=>{const r=await send('Runtime.evaluate',{expression,returnByValue:true,awaitPromise:true});if(r.exceptionDetails)throw new Error(JSON.stringify(r.exceptionDetails));return r.result.value;};
  const click=selector=>evaluate(`document.querySelector(${JSON.stringify(selector)}).click()`);
  const change=(id,value)=>evaluate(`document.getElementById(${JSON.stringify(id)}).value=${JSON.stringify(value)};document.getElementById(${JSON.stringify(id)}).dispatchEvent(new Event('change',{bubbles:true}));`);
  async function loaded(){for(let i=0;i<80;i++){if(await evaluate('Boolean(window.ATLAS)'))return;await delay(100);}throw new Error('Page failed to initialize');}
  await send('Runtime.enable');await send('Page.enable');
  await send('Emulation.setDeviceMetricsOverride',{width:1440,height:1050,deviceScaleFactor:1,mobile:false});
  await send('Page.navigate',{url:'http://127.0.0.1:8765/'});await loaded();
  const meta=JSON.parse(fs.readFileSync(path.join(__dirname,'snapshot.json')));
  assert.deepEqual(await evaluate('ATLAS.counts'),{nodes:meta.nodes,edges:meta.edges,tree:meta.tree_nodes});
  assert.equal(await evaluate('ATLAS.visible.length'),meta.nodes);reports.push('all nodes and edges loaded');
  await evaluate(`document.getElementById('search').value='MKcarry';document.getElementById('search').dispatchEvent(new Event('input'));`);await delay(220);
  assert(await evaluate(`ATLAS.visible.includes('rev:MKcarry') && ATLAS.visible.length < 500`));
  await click('#results [data-node="rev:MKcarry"]');assert.equal(await evaluate('ATLAS.selected'),'rev:MKcarry');
  await click('#detail .source-link');assert(await evaluate(`document.getElementById('source-dialog').open && document.getElementById('source-text').textContent.includes('MKcarry')`));await click('#close-source');
  reports.push('full-text search, selection and embedded source reader');
  await evaluate(`document.getElementById('search').value='___no_such_node_7f14___';document.getElementById('search').dispatchEvent(new Event('input'));`);await delay(220);
  assert.equal(await evaluate('ATLAS.visible.length'),0);await click('#clear-filters');
  await change('grade','证过');assert(await evaluate(`ATLAS.visible.length>0 && ATLAS.visible.length<ATLAS.counts.nodes`));await change('grade','');
  await click('[data-layer="5"]');assert(await evaluate(`ATLAS.visible.length<ATLAS.counts.nodes`));await click('#all-layers');
  reports.push('empty state, grade and layer filters');
  await click('[data-view="paths"]');assert.equal(await evaluate(`document.querySelectorAll('.path-card').length`),10);
  await click('[data-path-graph="1"]');assert.equal(await evaluate('ATLAS.visible.length'),6);
  await click('[data-view="tree"]');await change('depth','99');assert.equal(await evaluate('ATLAS.visible.length'),meta.tree_nodes);
  await delay(100);const treeShot=await send('Page.captureScreenshot',{format:'png'});fs.writeFileSync('/tmp/goldbach-atlas-tree.png',Buffer.from(treeShot.data,'base64'));
  await evaluate(`document.querySelector('[data-node="rev:R0"]').click()`);
  await click('[data-ancestors="rev:R0"]');assert.deepEqual(await evaluate('ATLAS.visible'),['rev:R0']);
  await click('#only-ancestors');assert.equal(await evaluate('ATLAS.visible.length'),meta.tree_nodes);
  reports.push('ten paths, evidence subgraph, full AND/OR tree and ancestor traversal');
  await click('[data-view="about"]');assert.equal(await evaluate(`document.querySelectorAll('.manifest-row').length`),await evaluate('ATLAS_DATA.manifest.length'));
  const downloads='/tmp/goldbach-atlas-downloads';fs.mkdirSync(downloads,{recursive:true});
  await send('Browser.setDownloadBehavior',{behavior:'allow',downloadPath:downloads});
  await click('[data-view="paths"]');await click('#download-ranks');
  const ranksPath=path.join(downloads,'goldbach-paths-2026-12-15.json');
  for(let i=0;i<30&&!fs.existsSync(ranksPath);i++)await delay(100);
  assert.equal(JSON.parse(fs.readFileSync(ranksPath)).paths.length,10);
  reports.push('machine-readable ranking export');
  await click('[data-view="graph"]');await click('#clear-selection');
  await delay(150);const desktop=await send('Page.captureScreenshot',{format:'png'});fs.writeFileSync('/tmp/goldbach-atlas-desktop.png',Buffer.from(desktop.data,'base64'));
  await send('Emulation.setDeviceMetricsOverride',{width:390,height:844,deviceScaleFactor:1,mobile:true});
  for(const view of ['graph','tree','paths','about']){
    await click(`[data-view="${view}"]`);await delay(80);
    const size=await evaluate(`({width:innerWidth,scroll:document.documentElement.scrollWidth})`);assert(size.scroll<=size.width+1,`${view} overflow ${JSON.stringify(size)}`);
  }
  await click('[data-view="paths"]');const mobile=await send('Page.captureScreenshot',{format:'png'});fs.writeFileSync('/tmp/goldbach-atlas-mobile.png',Buffer.from(mobile.data,'base64'));
  await click('#theme');await delay(50);reports.push('390px responsive views and theme switch');
  await send('Emulation.setDeviceMetricsOverride',{width:320,height:740,deviceScaleFactor:1,mobile:true});
  for(const view of ['graph','tree','paths','about']){await click(`[data-view="${view}"]`);await delay(40);assert(await evaluate('document.documentElement.scrollWidth<=innerWidth+1'),view+' 320px overflow');}
  reports.push('320px minimum-width views');
  const standalone='file://'+path.join(__dirname,'atlas-standalone.html');
  await send('Page.navigate',{url:standalone});await loaded();assert.equal(await evaluate('ATLAS.counts.nodes'),meta.nodes);
  assert.equal(await evaluate(`document.querySelectorAll('script[src],link[rel="stylesheet"]').length`),0);
  reports.push('standalone file loads with zero external dependencies');
  assert.deepEqual(errors,[]);
  const output={ok:true,counts:{nodes:meta.nodes,edges:meta.edges,tree:meta.tree_nodes},checks:reports,console_exceptions:errors.length};
  fs.writeFileSync(path.join(__dirname,'verification.json'),JSON.stringify(output,null,2)+'\n');
  console.log(JSON.stringify(output,null,2));ws.close();
})().catch(e=>{console.error(e);process.exit(1);});
