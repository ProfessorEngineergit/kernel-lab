// per category over the four development sets: OCCT's cases we miss, wrong ones, refused ones
const fs=require('fs'),S='/tmp/kl/';const rd=f=>new Map(fs.readFileSync(S+f,'utf8').trim().split('\n').map(JSON.parse).map(x=>[x.id,x]));
const T={};const miss=[];
for(const [a,b] of JSON.parse(process.argv[2])){const A=rd(a),B=rd(b);for(const [id,x] of A){const o=B.get(id);if(!o)continue;const t=T[x.category]??={n:0,us:0,occt:0,both:0,wrong:0,ref:0,ownr:0};t.n++;t.us+=x.pass;t.occt+=o.pass;t.both+=x.pass&&o.pass;if(!x.pass){x.unsupported?t.ref++:t.wrong++;if(o.pass)miss.push(x.category+' '+id+' '+(x.unsupported?'refused':'WRONG')+' '+(x.reasons||[]).join(';').slice(0,110))}}}
console.table(T);if(process.argv[3])miss.filter(m=>new RegExp(process.argv[3]).test(m)).forEach(m=>console.log(m))
