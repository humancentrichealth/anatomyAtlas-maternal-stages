# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0

from pathlib import Path
from collections import defaultdict, Counter
from itertools import product
import math, struct, json, hashlib, os
from math import atan2
def geometry(path):
 raw=path.read_bytes()
 table,count=struct.unpack_from("<II",raw,56)
 sections={raw[i]:raw[o:o+n] for i in range(table,table+24*count,24) for o,n in [struct.unpack_from("<II",raw,i+4)]}
 mesh=sections[1]
 flags,_,nv,nt,*bounds=struct.unpack_from("<HHII6f",mesh)
 end=40+nv*6
 samples=list(struct.iter_unpack("<3H",mesh[40:end]))
 pts=[tuple(lo+(hi-lo)*v/65535 for lo,hi,v in zip(bounds[:3],bounds[3:],p)) for p in samples]
 faces=list(struct.iter_unpack("<3H" if flags&1 else "<3I",mesh[end:]))
 assert len(faces)==nt
 return pts,faces,bounds,hashlib.sha256(mesh).hexdigest()
def mesh_planes(path,plane):
 p,f,_,_=geometry(path)
 return mesh_plane_data(p,f,plane)

def mesh_plane_data(p,f,plane):
 axis=max(range(3),key=lambda i:abs(plane[i]))
 u,v=[i for i in range(3) if i!=axis]
 ds=[sum(k*x for k,x in zip(plane,q))+plane[3] for q in p]
 adj=defaultdict(set)
 for face in f:
  intersections=set()
  for a,b in zip(face,face[1:]+face[:1]):
   x,y=ds[a],ds[b]
   if (x<0)==(y<0):continue
   t=x/(x-y)
   intersections.add(tuple(round((t*(p[b][k]-p[a][k])+p[a][k])*1e8) for k in (u,v)))
  if len(intersections)==2:
   a,b=intersections
   adj[a].add(b);adj[b].add(a)
 unsettled={p for p in adj if len(adj[p])!=2}
 pending=set(adj)
 groups=[]
 while pending:
  seed=pending.pop()
  if seed in unsettled:
   crowd={seed}
   stack=[seed]
   while stack:
    i=stack.pop()
    for j in adj[i]:
     if j not in crowd:
      crowd.add(j);pending.discard(j);stack.append(j)
    continue
   continue
  previous=seed
  current=next(iter(adj[seed]))
  loop=[seed]
  while current!=seed and current in pending and current not in unsettled:
   loop.append(current);pending.discard(current)
   previous,current=current,next(k for k in adj[current] if k!=previous)
  if current==seed:groups.append(loop)
 def inside(q,loop):
  x,y=q
  return sum((a[1]>y)!=(b[1]>y) and x<(b[0]-a[0])*(y-a[1])/(b[1]-a[1])+a[0] for a,b in zip(loop,loop[1:]+loop[:1]))%2
 return groups
 out=[]
 for loop in groups:
  twice=0; moment=[0,0]
  for a,b in zip(loop,loop[1:]+loop[:1]):
   det=a[0]*b[1]-a[1]*b[0]
   twice+=det
   moment[0]+=(a[0]+b[0])*det
   moment[1]+=(a[1]+b[1])*det
  if not twice:continue
  co=[0.,0.,0.]
  co[u]=1e-8*moment[0]/(3*twice)
  co[v]=1e-8*moment[1]/(3*twice)
  co[axis]=-(plane[3]+co[u]*plane[u]+co[v]*plane[v])/plane[axis]
  area=abs(twice)*.5e-16/abs(plane[axis])
  context=sum(inside(loop[0],other) for other in groups if other is not loop)%2==1
  out.append(dict(registeredInterior=context,areaM2=area,centroidM=co,points=len(loop)))
 return dict(nonDegreeTwo=len(unsettled),closedLoops=sorted(out,key=lambda c:-c['areaM2']))

from collections import deque,Counter
from functools import lru_cache
from itertools import product
from pathlib import Path
from struct import unpack_from,pack
from hashlib import sha256
import math,json
TET_EDGES=tuple(tuple(sign*x for x in d) for d in product((0,1),repeat=3) if any(d) for sign in (-1,1))
def renderer_field(path):
 r=path.read_bytes()
 v,e,n=unpack_from("<HBxI",r,4)
 assert r[:4]==b"SDFB" and v in (2,3) and e==1 and n
 scale=unpack_from("<f",r,36)[0]
 stride,remainder=divmod(len(r)-64,n)
 assert not remainder and stride>=64+1024+64
 bricks={}
 for off in range(64,len(r),stride):
  x,y,z,l=unpack_from("<IIIB",r,off)
  bricks[l,x,y,z]=off+64
 assert len(bricks)==n
 top=max(k[0] for k in bricks)
 size=tuple((dim*8-1)*2**top+1 for dim in unpack_from("<3I",r,40))
 origin=unpack_from("<3f",r,12); spacing=tuple(s/2**top for s in unpack_from("<3f",r,24))
 @lru_cache(maxsize=370000)
 def desc(level,p):
  x,y,z=p
  offset=bricks.get((level,x//8,y//8,z//8))
  if offset is not None:
   i=(x%8)+8*(y%8)+64*(z%8)
   q=unpack_from("<h",r,offset+2*i)[0]
   if q:return unpack_from("<f",pack("<f",q*scale))[0]
   return -scale/4 if r[offset+1024+i//8]&(1<<(i%8)) else scale/4
  if level==0:return 32767*scale
  return sum(desc(level-1,tuple(i//2+(b if i%2 else 0) for i,b in zip(p,corner))) for corner in product((0,1),repeat=3))/8
 def sample(p):return desc(top,p) or scale/4
 def nearest(p):return tuple(round((x-o)/d) for x,o,d in zip(p,origin,spacing))
 def world(p):return tuple(o+x*d for x,o,d in zip(p,origin,spacing))
 def in_bounds(p):return all(0<=x<n for x,n in zip(p,size))
 def edge(p):return any(x in (0,n-1) for x,n in zip(p,size))
 return dict(dim=size,origin=origin,spacing=spacing,top=top,n=n,hash=sha256(r).hexdigest()),sample,nearest,world,in_bounds,edge
CORNERS=((0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1))
TETS=((0,1,2,6),(0,2,3,6),(0,3,7,6),(0,7,4,6),(0,4,5,6),(0,5,1,6))
def section_caps(path, plane, polarity=1):
 meta,sample,nearest,world,ok,edge=renderer_field(path)
 n=meta["dim"]
 a=max(range(3),key=lambda i:abs(plane[i]))
 u,v=[i for i in range(3) if i!=a]
 coeff=[d*p for d,p in zip(meta["spacing"],plane)]
 bias=plane[3]+sum(o*d for o,d in zip(meta["origin"],plane))
 polys=[]; shared={}; parent=[]; boundary=[]
 def find(i):
  while parent[i]!=i:
   parent[i]=parent[parent[i]];i=parent[i]
  return i
 def interpolate(p,q,t):return tuple(a+(b-a)*t for a,b in zip(p,q))
 def at_boundary(p,q):
  return any(all(i[k]==end for i in p+q) for k in range(3) for end in [0,n[k]-1])
 for i,j in product(range(n[u]-1),range(n[v]-1)):
  basepos=-(bias+i*coeff[u]+j*coeff[v])/coeff[a]
  reach=abs(coeff[u]/coeff[a])+abs(coeff[v]/coeff[a])+0.01
  for center in range(max(0,math.floor(basepos-reach)),min(n[a]-1,math.floor(basepos+reach)+1)):
   cells=[tuple((center if k==a else i if k==u else j)+d[k] for k in range(3)) for d in CORNERS]
   ds=[bias+sum(x*d for x,d in zip(cell,coeff)) for cell in cells]
   ds=[x if abs(x)>1e-11 else 0. for x in ds]
   if not min(ds)<0<=max(ds):continue
   w=[world(c) for c in cells]; s=[polarity*sample(c) for c in cells]
   for tet in TETS:
    if not min(ds[k] for k in tet)<0<=max(ds[k] for k in tet):continue
    points=[]
    for l,k in enumerate(tet):
     if ds[k]==0:points.append((w[k],s[k],(cells[k],cells[k])))
     for m in tet[l+1:]:
      if ds[k]*ds[m]<0:
       t=ds[k]/(ds[k]-ds[m])
       points.append((interpolate(w[k],w[m],t),s[k]+(s[m]-s[k])*t,tuple(sorted((cells[k],cells[m])))))
    if len(points)<3 or max(p[1] for p in points)<=0:continue
    cu=sum(p[0][u] for p in points)/len(points);cv=sum(p[0][v] for p in points)/len(points)
    points.sort(key=lambda p:atan2(p[0][v]-cv,p[0][u]-cu))
    idx=len(parent);parent.append(idx);patch=[];border=False
    for p,q in zip(points,points[1:]+points[:1]):
     if p[1]>=0:patch.append(p[0])
     if p[1]*q[1]<0:patch.append(interpolate(p[0],q[0],p[1]/(p[1]-q[1])))
     if max(p[1],q[1])<=0:continue
     border|=at_boundary(p[2],q[2]) or (p[1]>0 and at_boundary(p[2],p[2])) or (q[1]>0 and at_boundary(q[2],q[2]))
     key=tuple(sorted((p[2],q[2])))
     if key in shared:parent[find(idx)]=find(shared[key])
     shared[key]=idx
    polys.append(patch);boundary.append(border)
 blocked={find(i) for i,b in enumerate(boundary) if b}
 groups=defaultdict(list)
 for i,p in enumerate(polys):
  k=find(i)
  if k not in blocked:groups[k].append(p)
 out=[]
 allcentroids=[]
 for patches in groups.values():
  area=0; tris=0; moments=[0,0,0]
  for p in patches:
   for r,t in zip(p[1:],p[2:]):
    q=p[0]
    area_tri=abs((r[u]-q[u])*(t[v]-q[v])-(r[v]-q[v])*(t[u]-q[u]))/(2*abs(plane[a]))
    if area_tri<1.e-18:continue
    area+=area_tri;tris+=1
    allcentroids.append(tuple((q[k]+r[k]+t[k])/3 for k in range(3)))
    for k in range(3):moments[k]+=(q[k]+r[k]+t[k])*area_tri/3
  if area:out.append(dict(areaM2=area,centroidM=[m/area for m in moments],triangles=tris))
 return allcentroids


def cap_centroid_filter(field,mesh,plane,polarity=1):
    loops=mesh_planes(mesh,plane)
    def area(loop):
        return abs(sum(u*w-v*z for (u,v),(z,w) in zip(loop,loop[1:]+loop[:1])))
    loops.sort(key=area,reverse=True)
    assert len(loops)>=2,(field,loops)
    def inside(q,loop):
        x,y=q
        return sum((a[1]>y)!=(b[1]>y) and x<(b[0]-a[0])*(y-a[1])/(b[1]-a[1])+a[0] for a,b in zip(loop,loop[1:]+loop[:1]))%2
    centroids=section_caps(field,plane,polarity)
    axes=[k for k in range(3) if k!=max(range(3),key=lambda j:abs(plane[j]))]
    coords=[tuple(p[k]*1e8 for k in axes) for p in centroids]
    genuine=sum(inside(p,loops[1]) and not any(inside(p,hole) for hole in loops[2:]) for p in coords)
    if polarity==-1:
        genuine=sum(sum(inside(p,loop) for loop in loops)%2==1 for p in coords)
    return len(centroids),genuine
