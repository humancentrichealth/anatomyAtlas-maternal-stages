# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
from pathlib import Path
from collections import Counter
import inspect
import sys
import native_helpers as h
p=Path(sys.argv[1])
ns=dict(vars(h))
source=inspect.getsource(h.proper_intersections).replace('len(found)>=25','len(found)>=15000')
exec(source,ns)
r=h.topology(p)
print("topol",r["passClosed"],r["triangles"],[(x["vertices"],x["signedVolumeMm3"],x["nonmanifoldEdges"]) for x in r["components"]],flush=True)
_,v,f,_=h.mesh_data(p)
components={}
def root(i):
    while components.get(i,i)!=i:
        i=components[i]
    return i
seam={}
for j,t in enumerate(v):
    components[j]=seam.setdefault(t,j)
for i,j,k in f:
    a=root(i)
    for l in (j,k):
        b=root(l)
        components[b]=a
pairs=ns["proper_intersections"](p)["properCrossings"]
counts=Counter()
clusters=Counter()
for i,j in pairs:
    x,y=tuple(sorted((root(f[i][0]),root(f[j][0]))))
    k=x,y
    if not counts[k]:
        print("first",i,j,x,y,[[tuple(round(c*1000,3) for c in v[k]) for k in f[t]] for t in (i,j)],flush=True)
    counts[k]+=1
    mean=tuple(round(sum(v[j][q]*1000 for j in f[i]+f[j])/6) for q in range(3))
    clusters[(i//300,mean)]+=1
print("pair counts",counts,flush=True)
print("cluster counts",sorted(clusters.items()),flush=True)
