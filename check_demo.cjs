const fs=require('node:fs'),vm=require('node:vm'),assert=require('node:assert/strict');
const file=fs.readFileSync(__dirname+'/docs/index.html','utf8');
const {cases,model}=vm.runInNewContext(file.split('<script id="model">')[1].split('</script>')[0]+'\n;({cases,model})');
const root=process.argv[2] || __dirname+'/pyg';
const read=f=>JSON.parse(fs.readFileSync(root+'/'+f+'.json','utf8'));
const movie=read('movies_results').results,sparse=read('sparse_results'),synthetic=read('draws').results.filter(r=>r.method==='pr');
assert.equal(cases.length,31);
assert.equal(new Set(cases.map(r=>r.label)).size,31);
for (const r of cases){
 const m=model(r);
 const ref=r.sparse?sparse.draws[0]:r.label.startsWith('IMDB')?movie.find(x=>x.dataset+' #'+x.id===r.label):synthetic.find(x=>x.c===r.c);
 const expected=ref.endpoint??ref.expected;
 assert(Math.abs(m.probability(m.budget)-expected)<1e-13);
 assert.equal(r.draws,ref.draws);
 assert.equal(r.count,ref.count??ref.counts[0]);
 assert.equal(m.probability(0),1);
 assert(m.probability(m.near)-m.base<=.01);
 assert(m.probability(m.near-1)-m.base>.01);
 assert(m.max>=m.near&&m.max>=m.budget);
 if(ref.uniform)assert.equal(ref.uniform,'1/'+m.u);
}
console.log('31 curves, recorded counts, and first 1 percentage point crossings passed.');
