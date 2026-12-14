"""Audit GTaxoGym's public RandomEdgeRewire on the archived TU movie graphs."""
import ast, hashlib, json, logging, warnings
from collections import Counter
from io import BytesIO
from pathlib import Path
from types import SimpleNamespace
from urllib.request import urlopen
from zipfile import ZipFile
import numpy as np
import torch

root=Path(__file__).resolve().parent
pin='c322d44c90321f3832db33441c87a92324cfc1b5'
src=f'https://raw.githubusercontent.com/G-Taxonomy-Workgroup/GTaxoGym/{pin}/gtaxogym/transform/perturbations/standard.py'
source_sha='06995c07b5d0fd0e2c478be39557d8f82b3ee9487fbfe5756918016e40453d9b'
archives={'IMDB-BINARY':'b291ec8b26d85c70faa2ba0a2433e1f407ed2ef5d0fc072d36b9a95e49a1bb27','IMDB-MULTI':'a4a302149ebf4c76fa1f0fb108baff89fcbf9d35de306b18f27a8419b9a1a690'}

def read(cache,url,sha):
    data=cache.read_bytes() if cache.exists() else urlopen(url,timeout=60).read()
    if hashlib.sha256(data).hexdigest()!=sha:raise ValueError('Digest mismatch')
    return data

class Input:
    def __init__(self,edge_index):self.edge_index=edge_index
    def __contains__(self,key):return key=='edge_index'

def load(transform=None):
    tree=ast.parse(read(root/'upstream.py',src,source_sha))
    node=next(t for t in tree.body if isinstance(t,ast.ClassDef) and t.name=='RandomEdgeRewire')
    if transform is not None:
        node=transform.visit(node)
    cfg=SimpleNamespace(seed=0)
    log=SimpleNamespace(detail=lambda s:None,warning=logging.warning)
    namespace=dict(np=np,torch=torch,cfg=cfg,BaseTransform=object,logging=log,warnings=warnings)
    exec(compile(ast.Module(body=[node],type_ignores=[]),src,'exec'),namespace)
    return namespace['RandomEdgeRewire'](0.5,False),cfg

def graphs(name):
    cache=root.parent/'work'/(name+'.zip')
    data=read(cache,'https://www.chrsmrrs.com/graphkerneldatasets/'+name+'.zip',archives[name])
    with ZipFile(BytesIO(data)) as f:
        prefix=name+'/'+name
        ids=[0]+list(map(int,f.read(prefix+'_graph_indicator.txt').splitlines()))
        sizes=Counter()
        rank=[0]*len(ids)
        for j,i in enumerate(ids[1:],1):
            rank[j]=sizes[i]
            sizes[i]+=1
        edges=[[] for _ in range(max(ids)+1)]
        counts=Counter()
        for line in f.read(prefix+'_A.txt').splitlines():
            a,b=map(int,line.split(b','))
            assert a!=b and ids[a]==ids[b]
            counts[a,b]+=1
            if counts[a,b]==1:edges[ids[a]].append((rank[a],rank[b]))
        assert all(x==counts[b,a]==2 for (a,b),x in counts.items())
    for i,e in enumerate(edges[1:],1):
        yield i,sizes[i],torch.tensor(sorted(e),dtype=torch.long).t().contiguous()

def metrics(original,output,n):
    old=original.numpy()[0]
    a,b=output.numpy()
    assert len(a)==len(old)
    original_degree=np.bincount(old,minlength=n)
    out_degree=np.bincount(a,minlength=n)
    unique=np.unique(a[a!=b]*n+b[a!=b])
    simple=np.bincount(unique//n,minlength=n)
    return dict(degrees_changed=not np.array_equal(original_degree,out_degree),
                degree_multiset_changed=not np.array_equal(np.sort(original_degree),np.sort(out_degree)),
                self_loop=bool(np.any(a==b)),repeated_nonloop=bool(len(unique)<np.count_nonzero(a!=b)),
                simple_degrees_changed=not np.array_equal(original_degree,simple))

def main():
    torch.set_num_threads(1)
    rewire,cfg=load()
    results=[]
    for name in archives:
        data=list(graphs(name))
        for seed in range(5):
            cfg.seed=seed
            totals=Counter()
            ids=[]
            for gid,n,g in data:
                out=rewire(Input(g)).edge_index
                stats=metrics(g,out,n)
                totals.update(stats)
                if stats['degrees_changed']:ids.append(gid)
            row=dict(dataset=name,seed=seed,graphs=len(data),**totals,degree_change_ids=ids)
            results.append(row)
            print(name,seed,len(data),dict(totals),flush=True)
    info=dict(source=src,source_sha256=source_sha,archives=archives,torch=str(torch.__version__),numpy=np.__version__,results=results)
    (root/'audit.json').write_text(json.dumps(info,indent=2)+'\n')

if __name__=='__main__':main()
