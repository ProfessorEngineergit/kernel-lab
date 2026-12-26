const fs=require('fs'),S='/tmp/kl/';const rd=f=>fs.readFileSync(S+f,'utf8').trim().split('\n').map(JSON.parse);
const bad=new Set(fs.readFileSync(S+'imp30.txt','utf8').trim().split('\n'));let n=0,k=0;const out={};
for(const [s,a,b] of [['corpus','f-corpus','n4-dev-all'],['dev2','f-dev2','n4-dev2'],['dev3','f-dev3','n3-dev3'],['dev4','f-dev4','n8o-dev4']]){const o=new Map(rd(b+'.jsonl').map(x=>[x.id,x]));for(const x of rd(a+'.jsonl')){if(x.pass||x.unsupported)continue;n++;if(bad.has(x.id.split('/').slice(0,2).join('/'))){k++;continue}(out[s]??=[]).push(x.id);console.log(s,x.id,'occt',o.get(x.id)?.pass,(x.reasons||[]).join(';').slice(0,130))}fs.writeFileSync(S+'wr-'+s+'.txt',(out[s]||[]).join('\n')+'\n')}
console.log(n,'wrong,',k,'on models with edges off their faces')
