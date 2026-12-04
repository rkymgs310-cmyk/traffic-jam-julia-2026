// Logic/data checks; optional real browser check: --browser
const fs=require('node:fs'),path=require('node:path'),vm=require('node:vm');
const assert=require('node:assert/strict');
const root=path.resolve(__dirname,'..');
const file=path.join(root,'results/persistence_animation.html');
const html=fs.readFileSync(file,'utf8');
assert(html.includes('id="conditions"'));
assert(html.includes('準備計算600秒'));
assert(html.includes('Godunov有限体積法、1600セル'));
assert(html.includes('応答係数aはこの方程式に入りません'));
assert(!/__SIMULATION_DATA__|__CONDITIONS__/.test(html));
const code=html.match(/<script>([\s\S]*?)<\/script>/)[1];
class Element{
  constructor(){this.attrs={};this.children=[];this.events={};this.value='3';this.textContent='';}
  setAttribute(k,v){this.attrs[k]=v;}appendChild(n){this.children.push(n);}
  addEventListener(k,f){this.events[k]=f;}
}
const ids=Object.fromEntries(['cars','density','time','play','rate','clock','reset'].map(id=>[id,new Element()]));
let nextFrame;
const context=vm.createContext({document:{getElementById:id=>ids[id],createElementNS:()=>new Element(),addEventListener(){}},requestAnimationFrame:f=>nextFrame=f});
vm.runInContext(code,context);
assert.equal(vm.runInContext('vehicles.length',context),80);
assert.equal(vm.runInContext('bands.length',context),400);
// Actual trajectory identity is preserved across the periodic boundary.
assert(vm.runInContext(`data.cars.every((f,i)=>i===0||f[0].every((x,k)=>x>=data.cars[i-1][0][k]&&x-data.cars[i-1][0][k]<3.5))`,context));
assert(vm.runInContext(`data.cars.some((f,i)=>i>0&&f[0].some((x,k)=>Math.floor(x/L)>Math.floor(data.cars[i-1][0][k]/L)))`,context));
assert(vm.runInContext(`data.density.every(f=>Math.abs(f.reduce((a,b)=>a+b,0)*L/f.length-80)<1e-4)`,context));
for(const t of [0,120,299.9,300]){
  vm.runInContext(`setTime(${t})`,context);
  assert(ids.clock.textContent.startsWith(t.toFixed(1)));
  for(const vehicle of vm.runInContext('vehicles',context))assert(!/NaN|undefined/.test(vehicle.g.attrs.transform));
}
ids.reset.events.click();assert.equal(vm.runInContext('time',context),0);
ids.play.events.click();nextFrame(1000);nextFrame(2000);
assert.equal(vm.runInContext('time',context),3);
ids.play.events.click();nextFrame(3000);assert.equal(vm.runInContext('time',context),3);
ids.time.value=120;ids.time.events.input();assert.equal(vm.runInContext('time',context),120);
console.log('Animation data, identity, periodic crossing, density conservation and controls passed.');

if(process.argv.includes('--browser'))browserCheck().catch(e=>{console.error(e);process.exitCode=1;});
async function browserCheck(){
 const {spawn}=require('node:child_process');
 const profile=path.join(root,'results',`animation-browser-${Date.now()}`);
 const child=spawn('C:\\Program Files (x86)\\Microsoft\\Edge\\Application\\msedge.exe',[
 '--headless','--disable-gpu','--no-first-run','--remote-debugging-port=0',`--user-data-dir=${profile}`,'about:blank'],{stdio:'ignore',windowsHide:true});
 const delay=ms=>new Promise(r=>setTimeout(r,ms));let socket;
 try{
  let port;for(let i=0;i<100;i++){try{port=+fs.readFileSync(path.join(profile,'DevToolsActivePort'),'utf8').split('\n')[0];break;}catch{}await delay(100);}
  assert(port,'Browser debugging endpoint did not start');
  const target=await (await fetch(`http://127.0.0.1:${port}/json/new?about:blank`,{method:'PUT'})).json();
  socket=new WebSocket(target.webSocketDebuggerUrl);await new Promise((r,j)=>{socket.onopen=r;socket.onerror=j;});
  let seq=0;const pending=new Map();
  socket.onmessage=e=>{const x=JSON.parse(e.data),p=pending.get(x.id);if(p){pending.delete(x.id);x.error?p.reject(x.error):p.resolve(x.result);}};
  const send=(method,params={})=>new Promise((resolve,reject)=>{const id=++seq;pending.set(id,{resolve,reject});socket.send(JSON.stringify({id,method,params}));});
  const evaluate=async expression=>{const r=await send('Runtime.evaluate',{expression,returnByValue:true});if(r.exceptionDetails)throw new Error(JSON.stringify(r.exceptionDetails));return r.result.value;};
  await send('Emulation.setDeviceMetricsOverride',{width:1200,height:1000,deviceScaleFactor:1,mobile:false});
  await send('Page.navigate',{url:require('node:url').pathToFileURL(file).href});
  for(let i=0;i<100;i++){if(await evaluate('typeof setTime === "function" && document.readyState === "complete"'))break;await delay(100);}
  assert.equal(await evaluate('vehicles.length'),80);
  async function screenshot(name){const r=await send('Page.captureScreenshot',{format:'png',captureBeyondViewport:false});fs.writeFileSync(path.join(root,'results',name),Buffer.from(r.data,'base64'));}
  await screenshot('persistence_animation_initial.png');
  await evaluate('document.getElementById("play").click()');await delay(900);
  await evaluate('document.getElementById("play").click()');
  assert(await evaluate('time > 0'),'Real-time playback must advance');
  const paused=await evaluate('time');await delay(250);assert.equal(await evaluate('time'),paused);
  await evaluate('slider.value=120;slider.dispatchEvent(new Event("input"))');assert.equal(await evaluate('time'),120);
  await screenshot('persistence_animation_120s.png');
  await evaluate('document.getElementById("reset").click()');assert.equal(await evaluate('time'),0);
  await evaluate('document.getElementById("conditions").scrollIntoView()');
  await screenshot('persistence_animation_conditions.png');
  await evaluate('window.scrollTo(0,0)');
  await send('Emulation.setDeviceMetricsOverride',{width:390,height:844,deviceScaleFactor:1,mobile:true});
  await screenshot('persistence_animation_mobile.png');
  assert(await evaluate('document.documentElement.scrollWidth <= window.innerWidth'));
  console.log('Real Edge: playback, pause, seek, reset and mobile width passed; screenshots saved.');
  await send('Browser.close').catch(()=>{});
 }finally{if(socket)socket.close();child.kill();}
}
