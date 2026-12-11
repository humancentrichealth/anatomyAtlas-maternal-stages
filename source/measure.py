# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native stage coordinates and route replay for the registered chart."""
from collections import defaultdict
from itertools import product
from math import floor,dist
from pathlib import Path
import json,re
import author as a
import native_helpers as h
from physical import Surface

PANEL_ROLES=("cervicovaginal_continuous_gravid_wall","amniotic_wet_wall","occupied_endocervical_mucus",
 "deformed_urinary_bladder","bounded_urinary_bladder_inner_wall","rectal_and_sigmoid_context",
 "haustrated_ascending_transverse_descending_colon","left_mesenteric_bowel_loop","right_mesenteric_bowel_loop",
 "paired_diaphragmatic_domes","pubic_symphysis","umbilical_fascial_recess","xiphoid_process","spiral_1_lobular_chamber")

def read(path):
    return json.loads(h.fs(Path(path)).read_text(encoding="utf8"))

class PartSurface(Surface):
    def __init__(self, triangles):
        self.triangles=triangles
        self.vertices=set(p for r in triangles for p in r)
        self.records=[]
        for u,v,w in triangles:
            self.records.append((tuple(min(q) for q in zip(u,v,w)),tuple(max(q) for q in zip(u,v,w)),
               u,a.sub(v,u),a.sub(w,u)))
    def contains(self,q):
        reach=a.add(q,(.951,.169,.347),.48)
        return (len(self.hits(q,reach))%2)==1
    def bounds(self):
        return [[fn(x[i] for x in self.vertices) for i in range(3)] for fn in (min,max)]
    def extent(self):
        return [v-u for u,v in zip(*self.bounds())]

def surfaces(path,source):
    _,p,f,_=h.mesh_data(path)
    keys={}
    indices=[keys.setdefault(t,len(keys)) for t in p]
    uf=list(range(len(keys)))
    def root(k):
        while k!=uf[k]:
            uf[k]=uf[uf[k]]
            k=uf[k]
        return k
    for face in f:
        i,j,k=(root(indices[x]) for x in face)
        uf[j]=i
        uf[k]=i
    coords=defaultdict(list)
    for x,i in keys.items():
        coords[tuple(floor(v*20000) for v in x)].append((x,root(i)))
    sections={}
    for row in source.read_text(encoding="utf8").splitlines():
        m=re.match(r'^let\s+(ga\d+_\w+)=.*?"hypermedia.manifold.loft",\{sections:(.*),interpolation:',row)
        if m:
            name,data=m.groups()
            sections[name]=json.loads(data)
    components=defaultdict(list)
    for face in f:
        components[root(indices[face[0]])].append([p[i] for i in face])
    labels={}
    for name,rings in sections.items():
        if not any(name.endswith(k) for k in PANEL_ROLES):
            continue
        votes=defaultdict(int)
        for r in rings[::max(1,len(rings)//13)]:
            for v in r[::max(1,len(r)//11)]:
                x,y,z=(floor(u*20000) for u in v)
                hits=[(dist(p,v),k) for i,j,l in product((-1,0,1),repeat=3)
                      for p,k in coords.get((x+i,y+j,z+l),())]
                if hits:
                    err,k=min(hits)
                    if err<.000031:
                        votes[k]+=1
        if not votes:
            raise ValueError(("No actual native role",name))
        component=max(votes,key=votes.get)
        labels[name]=PartSurface(components[component])
    return labels

def intersections(surface,q,axis,r):
    b=a.add(q,axis,-r)
    e=a.add(q,axis,r)
    return [a.lerp(b,e,x) for x in surface.hits(b,e)]

def positive_path(surface,points,head=True):
    route=points[1:] if head else points
    assert len(route)>2
    walls=[surface.hits(p,q) for p,q in zip(route,route[1:])]
    assert not any(walls),[(i,h) for i,h in enumerate(walls) if h]
    yes=sum(surface.contains(p) for p in route)
    assert yes==len(route),(yes,len(route))
    return dict(centerlineM=route,segments=len(route)-1,properSurfaceHits=0,
       finiteModelLengthM=sum(dist(p,q) for p,q in zip(route,route[1:])))

def stage_readback(ga,leaf,source,paths):
    role=surfaces(leaf,source)
    def body(k):return role[a.tags(ga,k)]
    def bounds(k):return body(k).bounds()
    haus=body("haustrated_ascending_transverse_descending_colon")
    right=body("right_mesenteric_bowel_loop")
    left=body("left_mesenteric_bowel_loop")
    grav=body("cervicovaginal_continuous_gravid_wall")
    amniotic=body("amniotic_wet_wall")
    muc=body("occupied_endocervical_mucus")
    bed=body("spiral_1_lobular_chamber")
    torso=grav.bounds()
    pub=bounds("pubic_symphysis")[1][1]
    um=a.lerp(*bounds("umbilical_fascial_recess"),.5)[1]
    xi=bounds("xiphoid_process")[0][1]
    y_top=torso[1][1]
    y_axis=(0.,1.,0.)
    z_axis=(0.,0.,1.)
    thickness=[]
    top,low,*_=a.BODY[ga]
    for tag,y in (("lowerCorpus",.016 if ga==38 else low+.225*(top-low)),("midCorpus",low+.525*(top-low)),("supraplacental",low+.803*(top-low))):
        ox,oz,_,_,_=a.profile(ga,y)
        world=a.frame((ox,y,oz),ga)
        cortex=intersections(grav,world,z_axis,.320)
        water=intersections(amniotic,world,z_axis,.320)
        assert len(cortex)==2 and len(water)==2,(ga,y,cortex,water)
        assert cortex[0][2]<water[0][2]<water[1][2]<cortex[1][2]
        thickness.append(dict(station=tag,anteriorWallM=cortex[1][2]-water[1][2],
            posteriorWallThroughPlacentalBurdenM=water[0][2]-cortex[0][2],referenceM=world,
            nativeCorticalIntersectionsM=cortex,nativeAmnioticIntersectionsM=water))
    stage_trace=[]
    for rec in paths:
        path=rec["centerlineM"]
        if rec["stage"]!=ga:continue
        proof=positive_path(bed,path)
        assert not any(amniotic.contains(p) for p in proof["centerlineM"])
        assert all(grav.contains(p) for p in proof["centerlineM"])
        stage_trace.append({**rec,**proof,"physicallySeparateFromAmnion":True,"nativePort":rec["port"]})
    natural_inlet=a.INLET[ga]
    cutoff=a.BASE[ga]+.0015
    pathway=[a.frame(a.mean(a.lower_ring(ga,y,True)),ga) for y in a.via_station(natural_inlet,cutoff,31)]
    entrance=[a.add(pathway[0],y_axis,-.007),*pathway]
    hits=[grav.hits(p,q) for p,q in zip(entrance,entrance[1:])]
    assert not any(hits),hits
    assert not any(amniotic.contains(p) for p in entrance)
    assert not any(muc.contains(p) for p in entrance)
    lumen=a.frame(a.mean(a.lower_ring(ga,(a.BASE[ga]+a.OS[ga])/2,True)),ga)
    assert muc.contains(lumen) and not amniotic.contains(lumen)
    # A positive non-crossing corridor from the vagina ends at geometric
    # mucus. A separate amniotic point is across the closed internal os.
    internal=a.OS[ga]
    closed=[a.frame(a.mean(a.lower_ring(ga,y,True)),ga) for y in (internal-.003,internal+.003)]
    assert grav.hits(*closed)
    d={
      "bladder":bounds("deformed_urinary_bladder"),
      "colon":haus.bounds(),"rightBowel":right.bounds(),"leftBowel":left.bounds(),
      "diaphragm":bounds("paired_diaphragmatic_domes"),"rectum":bounds("rectal_and_sigmoid_context")}
    for organ in (haus,right,left,body("deformed_urinary_bladder"),body("paired_diaphragmatic_domes")):
        # The measured meshes are separately closed and crossed none of the
        # maternal tract in the exact surface intersection screen.
        assert not any(grav.contains(p) for p in sorted(organ.vertices)[::max(1,len(organ.vertices)//13)])
    return dict(gestationalWeeks=ga,stageLeaf=h.pin(leaf),recipe=h.pin(source),translationM=[a.ORIGIN[ga],0.,0.],
       fundalPositionYM=y_top,pubicSymphysisTopYM=pub,umbilicusYM=um,inferiorXiphoidYM=xi,
       fundusRelativeToPubisM=y_top-pub,fundusRelativeToUmbilicusM=y_top-um,
       fundusRelativeToXiphoidM=y_top-xi,uterineOuterBoundsM=torso,
       trueMyometrialThickness=thickness,actualVisceralBounds=d,
       lumenOccupancy=dict(endocervicalOccupiedAnchorM=lumen,mucusBoundsM=muc.bounds(),
           ectocervicovaginalRouteM=entrance,properNativeWallHits=0,closedInternalOsProofM=closed),
       nativeSpiralRouteWitness=stage_trace,amnioticBoundsM=amniotic.bounds(),placentalBedBoundsM=bed.bounds())
