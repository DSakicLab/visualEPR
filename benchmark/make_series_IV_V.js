// new validation spectra: same recipe as the published Series II, new seeds; P: the same with a phase error of 2-12 degrees
const fs=require('fs'),E=require('./../docs/eprfit.js');
function gen(id,count,snr,ph){const seed=(987653+id*7919)>>>0;let st=seed;const u=()=>(st=(Math.imul(1664525,st)+1013904223)>>>0,(st+.5)/2**32),R=(a,b)=>a+(b-a)*u(),G=()=>Math.sqrt(-2*Math.log(u()))*Math.cos(2*Math.PI*u());
for(let i=0;i<20;i++)u();const x=Array.from({length:1024},(_,j)=>3479+66*j/1023),comps=[],cp=[];
for(let i=0;i<count;i++){let an;do{an=R(7.5,17);}while(cp.some(t=>Math.abs(t-an)<=1));cp.push(an);const w=R(.4,1),nu=[{el:'N',n:1,A:[an]}],g=Math.floor(u()*3);for(let j=0;j<g;j++)nu.push({el:'H',n:1+Math.floor(u()*2),A:[R(Math.max(1,1.2*w),14)]});comps.push({g:[R(2.005,2.007)],w,lor:R(20,100),amount:R(25,100),nuclei:nu});}
const phase=ph?(u()<.5?-1:1)*R(2,12):0,c=E.simulate(x,9.86e9,comps,{modG:0,phase}),sd=(Math.max(...c)-Math.min(...c))/(2*snr);return {s:ph?'P':'V',id,seed,snr,nT:count,phaseTrue:phase,x,y:Array.from(c,v=>v+sd*G()),freq:9.86e9,truth:comps.map(r=>({g:r.g,w:r.w,nuclei:r.nuclei,kiv:null})),opt:{regime:'solution',elements:['H','N'],modG:0}};}
const D=[];let id=0;for(const n of [1,2,3])for(const s of [200,50,20])for(let m=0;m<(s===200?16:15);m++)D.push(gen(++id,n,s,false));
for(const n of [1,2,3])for(const s of [200,50])for(let m=0;m<10;m++)D.push(gen(++id,n,s,true));
fs.writeFileSync(__dirname+'/series_IV_V.json',JSON.stringify(D));console.log(D.length,D.filter(d=>d.s==='V').length);
