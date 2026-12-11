# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Independent geometric masks for native signed maternal cut tissue and space."""
from collections import deque
from itertools import product
from math import dist
from pathlib import Path

import author as a
import local_carriers as local
import measure as m
import native_helpers as h
DEPTH_SOURCE=a.ROOT/"supervisor/maternal-native-mucus-normalized-depth.json"
DEPTH_SOURCE_SHA="705f37fe63269cea1d0564976eceba4ba44729f2b5dde166a8edbd852f1ad5ff"
DEPTH_BASIS=("At the scored axial section, d is distance from the mean native mucus contour point divided "
             "by distance to the first endocervical lumen-contour hit in the same direction. The reported upper "
             "bound is the maximum mucus radius ratio within the 360 native one-degree ray samples.")

from cap_geometry import cap_centroid_filter,mesh_planes,mesh_plane_data,section_caps,renderer_field,TET_EDGES

def local_path(ga,kind,revision):
    run={("amnion",38):"native-f",("bed",38):"native-i"}.get((kind,ga),"native-c")
    return a.ROOT/run/f"{kind}-ga{ga}"/"export"

def loop_area2(loop):
    return abs(sum(x0*y1-x1*y0 for (x0,y0),(x1,y1) in zip(loop,loop[1:]+loop[:1])))

def within(pair,loop):
    x,y=pair
    result=0
    for p,q in zip(loop,loop[1:]+loop[:1]):
        if (p[1]>y)!=(q[1]>y) and x<p[0]+(q[0]-p[0])*(y-p[1])/(q[1]-p[1]):
            result^=1
    return result

def projected(plane,coords):
    axis=max(range(3),key=lambda k:abs(plane[k]))
    dims=[k for k in range(3) if k!=axis]
    return [tuple(p[k]*1.e8 for k in dims) for p in coords]

def closure(field,seed):
    meta,value,nearest,world,inbounds,edge=renderer_field(h.fs(field))
    start=nearest(seed)
    assert value(start)>0,(field,seed,world(start),value(start))
    hit={start}
    pending=deque((start,))
    reached=False
    while pending:
        at=pending.popleft()
        if edge(at):
            reached=True
            break
        for delta in TET_EDGES:
            cell=tuple(x+d for x,d in zip(at,delta))
            if cell not in hit and inbounds(cell) and value(cell)>0.:
                hit.add(cell)
                pending.append(cell)
    return dict(signedSeedM=world(start),signedClearanceM=value(start),reachableNodes=len(hit),
       rendererExteriorReached=reached,grid=meta)

def pair_wet_faces(kind,ga,whole,part_set,local_file,plane,seed):
    names={"amnion":"amniotic_wet_wall","bed":"spiral_1_lobular_chamber",
           "canal":"cervicovaginal_continuous_gravid_wall"}
    raw=part_set[a.tags(ga,names[kind])]
    src=m.PartSurface(m.Surface(local_file).triangles)
    axis=(1.,0.,0.) if kind=="canal" else (0.,0.,1.)
    shift=(0.,0.,1.) if kind=="canal" else (1.,0.,0.) if kind=="amnion" else (0.,1.,0.)
    radius={"amnion":.31,"bed":.045,"canal":.010}[kind]
    width={"amnion":a.BODY[ga][2]*.32,"bed":a.BED[ga][1]*.42,"canal":.0011}[kind]
    if ga==38 and kind=="amnion":
        shift=(0.,1.,0.); width=.018
    samples=[]
    for k in range(-4,5):
        q=a.add(seed,shift,width*k/4)
        a1=m.intersections(raw,q,axis,radius)
        b1=m.intersections(src,q,axis,radius)
        if len(a1)!=2 or len(b1)<2:
            continue
        b2=[min(b1,key=lambda p:dist(p,t)) for t in a1]
        error=max(dist(p,q) for p,q in zip(a1,b2))
        if error>.00012:
            continue
        samples.append(dict(raySeedM=q,primaryWetSurfacesM=a1,regionalWetSurfacesM=b2,
           driftM=error,primarySectionSpanM=dist(*a1)))
    assert len(samples)>=5,(ga,kind,samples)
    return samples

def native_component_contours(surface,plane):
    nodes={}
    faces=[tuple(nodes.setdefault(p,len(nodes)) for p in tri) for tri in surface.triangles]
    return mesh_plane_data(list(nodes),faces,plane)

def inspect(kind,ga,revision,primary,components):
    root=local_path(ga,kind,revision)
    name,plane,seed=local.parameters(kind,ga)
    role=f"{kind}-ga{ga}"
    leaf=root/(role+".10d")
    field=leaf.with_suffix(".sdfb")
    assert h.section_bytes(leaf,24)==h.fs(field).read_bytes()
    cut=root/"scored"/(name+".json")
    raw=m.read(cut)
    assert max(abs(x-y) for x,y in zip(raw["plane_abcd"],plane))<1.e-8
    named=sum(p["index_count"]//3 for p in raw["pick_groups"] if p["surface_region"]==2 and p["iri"]==a.CAVITIES[kind])
    assert raw["lumen_triangles"]==named
    _,genuine=cap_centroid_filter(h.fs(field),h.fs(leaf),plane)
    _,tissue=cap_centroid_filter(h.fs(field),h.fs(leaf),plane,-1)
    assert 350<=genuine<=named and min(tissue,raw["cut_wall_triangles"])>=200,(kind,ga,genuine)
    loops=mesh_planes(h.fs(leaf),plane)
    assert len(loops)==2
    tissue_faces=projected(plane,section_caps(h.fs(field),plane,-1))
    true_tract=native_component_contours(components[a.tags(ga,"cervicovaginal_continuous_gravid_wall")],plane)
    other=[]
    for role in ("amniotic_wet_wall","spiral_1_lobular_chamber"):
        other.extend(native_component_contours(components[a.tags(ga,role)],plane))
    native_wall=sum(sum(within(q,r) for r in loops)%2 and sum(within(q,r) for r in true_tract)%2
                    and not any(within(q,r) for r in other) for q in tissue_faces)
    assert native_wall>=200,(kind,ga,native_wall)
    state=dict(stage=ga,kind=kind,leaf=h.pin(leaf),field=h.pin(field),descriptor=h.pin(cut),
        member="outputs/scored/"+name+".json",sourceSha256=h.sha(leaf),sectionPlane=plane,
        rawLumenTriangles=named,genuineLumenTriangles=genuine,wholePhysicalLumenTriangles=genuine,
        rawWallTriangles=raw["cut_wall_triangles"],qualifiedWallTriangles=min(native_wall,tissue,raw["cut_wall_triangles"]),exactPrimaryTissueOverlapTriangles=native_wall,
        excludedBoundaryTriangles=named-genuine,offTargetComponents=0,
        actualContoursMm2=sorted(loop_area2(r)/2e10 for r in loops),
        matchedNativeWallRays=pair_wet_faces(kind,ga,primary,components,leaf,plane,seed),
        localSignedComponent=closure(field,seed))
    assert not state["localSignedComponent"]["rendererExteriorReached"],(kind,ga,state["localSignedComponent"])
    if kind!="canal":
        return state
    iroot=local_path(ga,"intact",revision)
    ikey,iplane,iseed=local.parameters("intact",ga)
    ileaf=iroot/f"intact-ga{ga}.10d"
    ifield=ileaf.with_suffix(".sdfb")
    ijson=iroot/"scored"/(ikey+".json")
    occupancy=iroot/f"mucus-occupancy-ga{ga}.10d"
    assert h.section_bytes(ileaf,24)==h.fs(ifield).read_bytes() and iplane==plane
    mucus_contours=mesh_planes(h.fs(occupancy),plane)
    assert len(mucus_contours)==1
    cap_points=section_caps(h.fs(field),plane)
    cap_pairs=projected(plane,cap_points)
    wet=min(loops,key=loop_area2)
    tissue_centres=projected(plane,section_caps(h.fs(ifield),plane,-1))
    occupied=sum(within(x,mucus_contours[0]) and within(x,wet) for x in cap_pairs)
    intact=sum(within(x,mucus_contours[0]) for x in tissue_centres)
    row=m.read(ijson)
    assert min(intact,row["cut_wall_triangles"])>=200 and occupied>=350,(ga,occupied,intact)
    axis=(1.,0.,0.)
    real_plug=components[a.tags(ga,"occupied_endocervical_mucus")]
    exact_plug=m.PartSurface(m.Surface(occupancy).triangles)
    body_intercepts=m.intersections(real_plug,seed,axis,.012)
    study_intercepts=m.intersections(exact_plug,seed,axis,.012)
    assert len(body_intercepts)==len(study_intercepts)==2
    assert max(dist(p,q) for p,q in zip(body_intercepts,study_intercepts))<.000022
    independent=h.pin(DEPTH_SOURCE,DEPTH_SOURCE_SHA)
    depth=m.read(DEPTH_SOURCE)["depth"][str(ga)]
    assert depth["sourceSha"]==h.sha(leaf) and depth["occupantSha"]==h.sha(occupancy) and depth["cutSha"]==h.sha(cut)
    depths=[depth["normalisedDepthMin"],depth["normalisedDepthMax"]]
    assert depths[0]==0 and 0<depths[1]<1
    state.update(measuredRadialDepthBasis=DEPTH_BASIS,independentNativeDepthEvidence=independent,
         actualRadialClearanceMm=depth["radialGapMm"],minimumDirectionalOccupancy=depth["directionalMinOccupancy"],
         radialDepthRayCount=360,radialDepthOriginM=depth["centerM"],compartmentOccupancy="tissue-occupied-dissection-interface",occupancyIri=a.CAVITIES[kind],
         genuineLumenTriangles=occupied,excludedBoundaryTriangles=named-occupied,
         excludedExistingUnoccupiedClearance=genuine-occupied,excludedContourBorder=named-genuine,
         intactPrimarySha256=h.sha(primary),intactTissueSourceSha256=h.sha(ileaf),
         intactTissueSection="outputs/scored/"+ikey+".json",intactTissueIri=a.MUCOUS,
         qualifiedIntactTissueTriangles=min(intact,row["cut_wall_triangles"]),
         intactTissueSource=h.pin(ileaf),intactTissueDescriptor=h.pin(ijson),intactTissueField=h.pin(ifield),
         intactOccupantOnly=h.pin(occupancy),actualPlugDiameterM=dist(*body_intercepts),
         exactMucusInterfaces=dict(primary=body_intercepts,independentOccupant=study_intercepts),
         actualMucusContourMm2=loop_area2(mucus_contours[0])/2e10,
         sameCoordinateInterfaceProof=True,radialDepth=depths)
    return state
