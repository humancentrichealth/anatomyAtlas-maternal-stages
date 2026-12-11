# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Relate native crossings to the authored editable bindings."""
from pathlib import Path
import json,re,sys
from collections import Counter,defaultdict
from itertools import product
from math import dist,floor
import native_helpers as h
folder=Path(sys.argv[1])
p=next((folder/'export').glob('*.10d'))
_,v,f,_=h.mesh_data(p)
policy={}; groups=defaultdict(list)
for line in (folder/'source.vibe').read_text().splitlines():
 if (m:=re.match(r'^let (\w+)=capability.invoke\("hypermedia.manifold.loft",\{sections:(.*),interpolation:"linear",caps:(?:true|false)\}\);',line)):
  name,rings=m.groups()
  rings=json.loads(rings)
  for r in rings:
   for xyz in r:
    groups[tuple(floor(x*50000) for x in xyz)].append((xyz,name))
print('authored voxels',len(groups),flush=True)
def vertex_label(k):
 if k in policy:return policy[k]
 p=v[k]
 a,b,c=(floor(x*50000) for x in p)
 rs=[(dist(p,xyz),tag) for i,j,k in product((-1,0,1),repeat=3) for xyz,tag in groups.get((a+i,b+j,c+k),())]
 result=min(rs)[1] if rs else None
 policy[k]=result
 return result
def label(face):
 keys=Counter(k for i in f[face] if (k:=vertex_label(i)) is not None)
 return keys.most_common(1)[0][0] if keys else 'vertebral-cortex'
names=Counter()
for row in (folder/'crossings.log').read_text().splitlines():
 if row.startswith('first'):
  _,i,j,_,_,_=row.split(maxsplit=5)
  a,b=label(int(i)),label(int(j))
  def strip(s):return re.sub('^(?:(?:left|right)_)?t[0-9]+_', '',s)
  names[tuple(sorted((strip(a),strip(b))))]+=1
  print(i,j,a,b)
print(names)
