"""Try the smallest degree-preserving guard and audit all five seeds again."""
import ast
from collections import Counter
import json
import audit
from audit import root, torch, np

# The only intervention is to skip a swap when both indices coincide.
# All source and data checks are inherited from audit.py.
class AddGuard(ast.NodeTransformer):
    changed=0
    def visit_For(self,node):
        self.generic_visit(node)
        if node.lineno==131:
            assert node.body[1].lineno==133
            node.body.insert(2,ast.parse('if edge1 == edge2: continue').body[0])
            self.changed+=1
        return node

def modified():
    transform=AddGuard()
    f,cfg=audit.load(transform)
    assert transform.changed==1
    return f,cfg

def main():
    torch.set_num_threads(1)
    original,settings=audit.load()
    patched,config=modified()
    settings.seed=config.seed=10
    edges=torch.tensor([[0,1],[1,2],[2,3],[3,0]]).t()
    cycle=torch.cat((edges,edges.flip(0)),dim=1)
    bad=original(audit.Input(cycle)).edge_index
    good=patched(audit.Input(cycle)).edge_index
    degree=lambda graph:sorted(torch.bincount(graph[0],minlength=4).tolist())
    assert degree(bad)==[1,2,2,3] and degree(good)==degree(cycle)==[2]*4
    witness=dict(seed=10,ranks=[int(x) for x in np.random.default_rng(10).integers([4,4,2])],
                 input=cycle.tolist(),output=bad.tolist(),fixed=good.tolist(),
                 before=degree(cycle),after=degree(bad),guard=degree(good))
    print(witness,flush=True)
    rows=[]
    for name in audit.archives:
        data=list(audit.graphs(name))
        for seed in range(5):
            config.seed=seed
            totals=Counter()
            for gid,n,g in data:
                out=patched(audit.Input(g)).edge_index
                stats=audit.metrics(g,out,n)
                assert not stats['degrees_changed']
                totals.update(stats)
            rows.append(dict(dataset=name,graphs=len(data),seed=seed,**totals))
            print(rows[-1],flush=True)
    (root/'control.json').write_text(json.dumps(dict(witness=witness,results=rows),indent=2)+'\n')

if __name__=='__main__':main()
