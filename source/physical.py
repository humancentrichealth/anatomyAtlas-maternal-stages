# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0
"""Native finite-surface contact and physically cleared registered routes."""
from math import cos, pi, sin, dist
from struct import unpack_from
from pathlib import Path

import author as a
import native_helpers as h


class Surface:
    def __init__(self, path):
        _, p, f, _ = h.mesh_data(Path(path))
        self.triangles = [[p[i] for i in tri] for tri in f]
        self.records = []
        for u,v,w in self.triangles:
            mn=tuple(min(x) for x in zip(u,v,w))
            mx=tuple(max(x) for x in zip(u,v,w))
            self.records.append((mn,mx,u,a.sub(v,u),a.sub(w,u)))

    def hits(self, begin, end):
        mins=tuple(min(x,y)-1e-11 for x,y in zip(begin,end))
        maxs=tuple(max(x,y)+1e-11 for x,y in zip(begin,end))
        dx0,dy0,dz0=mins
        dx1,dy1,dz1=maxs
        d=a.sub(end,begin)
        hits=[]
        for mn,mx,origin,e1,e2 in self.records:
            if mn[0]>dx1 or mx[0]<dx0 or mn[1]>dy1 or mx[1]<dy0 or mn[2]>dz1 or mx[2]<dz0:
                continue
            normal=a.cross(d,e2)
            det=a.dot(e1,normal)
            if abs(det)<=1e-18:
                continue
            off=a.sub(begin,origin)
            u=a.dot(off,normal)/det
            if u < -1e-8 or u > 1+1e-8:
                continue
            q=a.cross(off,e1)
            v=a.dot(q,d)/det
            if v < -1e-8 or u+v > 1+1e-8:
                continue
            t=a.dot(e2,q)/det
            if 1e-8<t<1-1e-8:
                hits.append(t)
        hits.sort()
        return [s for i,s in enumerate(hits) if i==0 or s-hits[i-1]>1e-7]

