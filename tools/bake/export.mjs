import puppeteer from 'puppeteer-core';import fs from 'fs';
const b=await puppeteer.launch({executablePath:'/usr/bin/google-chrome',args:['--no-sandbox','--use-angle=swiftshader','--enable-unsafe-swiftshader','--ignore-gpu-blocklist'],headless:'new',protocolTimeout:600000});
const p=await b.newPage();await p.setViewport({width:800,height:500});const logs=[];p.on('pageerror',e=>logs.push('PAGEERR '+e.message));
await p.goto('http://localhost:8123/site/test.html',{waitUntil:'load'});
const t0=Date.now();while(Date.now()-t0<300000){const r=await p.evaluate(()=>[window.__ready,window.__err]);if(r[0]||r[1]){console.log('ready',r);break}await new Promise(r=>setTimeout(r,1000))}
const d=await p.evaluate(()=>window.__exportLM());
fs.mkdirSync('bake/in',{recursive:true});
for(const k of['pos','nor','tm'])fs.writeFileSync('bake/in/'+k+'.bin',Buffer.from(d[k],'base64'));
fs.writeFileSync('bake/in/scene.json',JSON.stringify({mats:d.mats,lights:d.lights,times:d.times,counts:d.counts}));
console.log('tris',Buffer.from(d.tm,'base64').length/4,'meshes',d.counts.length,'mats',d.mats.length,'lights',d.lights.length);console.log(logs.join('\n'));await b.close();
