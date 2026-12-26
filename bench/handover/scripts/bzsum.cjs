const j=JSON.parse(require("fs").readFileSync(process.argv[2]));let p=0,f=0;const by={},why={};
for(const t of j.testResults)for(const a of t.assertionResults){if(a.status==="passed")p++;else if(a.status==="failed"){f++;const n=t.name.replace(/.*bezier\//,"");(by[n]??=[]).push(a.title);const m=(a.failureMessages[0]||"").split("\n")[0].slice(0,150);(why[m]??=[]).push(n.split("/").pop()+": "+a.title.slice(0,60))}}
console.log("passed",p,"failed",f,"files failing",Object.keys(by).length, "suites broken", j.testResults.filter(t=>t.status==="failed"&&!t.assertionResults.length).map(t=>t.name.split("/").pop()+": "+(t.message||"").slice(0,120)));
for(const [m,l] of Object.entries(why).sort((a,b)=>b[1].length-a[1].length))console.log(l.length,m,"\n      ",l.slice(0,3).join(" | "));
