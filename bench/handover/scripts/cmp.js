const fs=require("fs");const L=f=>new Map(fs.readFileSync(f,"utf8").trim().split("\n").map(l=>JSON.parse(l)).map(r=>[r.id,r]));
const a=L(process.argv[2]),b=L(process.argv[3]);const st=x=>x.pass?"pass":x.unsupported?"unsup":"FAIL";const lr=[];
for(const[id,r]of a){const o=b.get(id);if(!o)continue;if(st(r)!==st(o))console.log(id,st(r),"->",st(o),(o.reasons||[]).join(";").slice(0,90));if(r.pass&&o.pass)lr.push(Math.log(r.ms/o.ms))}
console.log("speedup b over a (geo mean, both pass):",Math.exp(lr.reduce((x,y)=>x+y,0)/lr.length).toFixed(2),lr.length)
