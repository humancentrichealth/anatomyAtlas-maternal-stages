"""Native anatomical package helpers adapted from the Wave 59, 65, 67 and 68 producers.
Copyright (c) 2026 Timothy Charles Holborn
CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""
from collections import Counter, defaultdict
from datetime import datetime, timezone
from hashlib import sha256
from math import acos, asin, atan2, cos, hypot, pi, sin, sqrt, isfinite
from pathlib import Path
from struct import unpack_from
from itertools import product
import argparse
import io
import json
import os
import re
import subprocess
import sys

HERE=Path(__file__).resolve().parent
PRODUCTION=HERE.parent.parent
SYNTH=Path(r"C:\github\synth\target-prod\debug\synth.exe")
SYNTH_SHA="8f482ddbda9bf10644d927b88e6f6a25159f6f4ace2f8bcd087a06382a177e04"
RIGHTS="Copyright (c) 2026 Timothy Charles Holborn"
LICENSE="CC BY-NC-ND 4.0"
LICENSE_IRI="https://creativecommons.org/licenses/by-nc-nd/4.0/"
HEADER=f"# {RIGHTS}\n# {LICENSE} {LICENSE_IRI}\n"
ASSET_IRI="urn:qualia:anatomy:medical-atlas:digestive:adult-reference:adult-whole-pancreas-head-uncinate-neck-body-tail-main-wirsung-and-accessory-santorini-ducts-skl2:r2"
SLUG=ASSET_IRI.split(":")[-2]
RUN=os.getenv("ORAL_UPPER_RUN","native-a")
ATTEMPT=HERE/RUN
CANONICAL=HERE/"canonical"
NS="https://schema.qualiadb.org/medical-atlas#"
VAULT_FMA=Path("C:/github/ontology/biomedical/FMA/fma.q42")
VAULT_UBERON=Path("C:/github/ontology/biomedical/uberon/uberon.q42")


def fs(path):
    p=Path(path)
    if os.name=="nt":
        backslash=chr(92)
        if str(p).startswith(backslash*2+"?"+backslash):
            return p
        if len(str(p.absolute()))>=232:
            return Path(backslash*2+"?"+backslash+str(p.absolute()))
    return p

def sha(path):
    return sha256(fs(path).read_bytes()).hexdigest()


def pin(path, expected=None):
    actual = sha(path)
    if expected and actual != expected:
        raise SystemExit(f"digest mismatch {path}\n expected {expected}\n actual   {actual}")
    return {"path": Path(path).as_posix(), "sha256": actual, "bytes": fs(path).stat().st_size}


def write_text(path, text, overwrite=False):
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        prior = path.read_text(encoding="utf-8")
        if prior != text and not overwrite:
            raise SystemExit(f"refusing to overwrite differing {path}")
        if prior == text:
            return pin(path)
    path.write_text(text, encoding="utf-8", newline="\n")
    return pin(path)


def fmt(value):
    text = f"{value:.9f}".rstrip("0").rstrip(".")
    if text == "-0":
        return "0"
    return text


def native(cwd, args, log=None, timeout=3600, check=True):
    heartbeat()
    pin(SYNTH,SYNTH_SHA)
    env={**os.environ,"SYNTH_INPUT_ROOT":r"C:\github","SYNTH_OUTPUT_ROOT":str(HERE)}
    command=[str(SYNTH),*map(str,args)]
    if log is None:
        return subprocess.run(command,cwd=cwd,env=env,timeout=timeout,capture_output=True,encoding="utf8",check=check)
    log.parent.mkdir(parents=True,exist_ok=True)
    with log.open("wb") as stream:
        result=subprocess.run(command,cwd=cwd,env=env,timeout=timeout,stdout=stream,stderr=subprocess.STDOUT)
    if check and result.returncode:
        raise subprocess.CalledProcessError(result.returncode,command,output=log.read_text(encoding="utf8",errors="replace"))
    return result


def loft(name, rings, caps=True, samples=2):
    return (f'let {name} = capability.invoke("hypermedia.manifold.loft", {{'
            f'sections: [{vibe_sections(rings)}], interpolation: "cubic",'
            f' samples: {samples}, caps: {str(caps).lower()} }});')


def assembly(name, parts):
    rows = ",".join(f'{{key: "{part}", mesh: {part}}}' for part in parts)
    return (f'let {name} = capability.invoke("hypermedia.manifold.sweep_assembly_profile",'
            f' {{title: "{name}", parts: [{rows}] }});')


def file_bank(lines, entries):
    return "\n".join(lines) + "\nlet mut asset = {files: [\n" + ",\n".join(
        f'{{key: "{key}", resource: {handle}}}' for key,handle in entries.items()
    ) + "\n]};\n"


def section_bytes(path, wanted):
    data = fs(path).read_bytes()
    if data[:6] != b"10d\0\2\0":
        raise ValueError(f"Unexpected 10D header in {path}")
    table, count = unpack_from("<II",data,56)
    for i in range(count):
        row = table+24*i
        if data[row] == wanted:
            pos,size = unpack_from("<II",data,row+4)
            return data[pos:pos+size]
    raise ValueError(f"Missing 10D section {wanted:#x} in {path}")


def mesh_data(path):
    mesh = section_bytes(path, 1)
    flags, verts, tris = unpack_from("<H2xII",mesh,0)
    quantized = [unpack_from("<3H",mesh,40+6*i) for i in range(verts)]
    face_format, width = ("<3H",6) if flags & 1 else ("<3I",12)
    faces = [unpack_from(face_format,mesh,40+6*verts+width*j) for j in range(tris)]
    lo,hi = unpack_from("<3f",mesh,12),unpack_from("<3f",mesh,24)
    xyz = [tuple(a+(b-a)*v/65535 for a,b,v in zip(lo,hi,q)) for q in quantized]
    return quantized,xyz,faces,[lo,hi]


def topology(path):
    quantized,points,faces,bounds = mesh_data(path)
    lookup = dict(zip(quantized,points))
    edges = Counter()
    winding = Counter()
    neighbors = defaultdict(set)
    degenerate = 0
    for i,j,k in faces:
        tri = [quantized[i],quantized[j],quantized[k]]
        if len(set(tri)) != 3:
            degenerate += 1
            continue
        for a,b in zip(tri,tri[1:]+tri[:1]):
            pair = tuple(sorted((a,b)))
            edges[pair] += 1
            winding[pair] += 1 if a < b else -1
            neighbors[a].add(b)
            neighbors[b].add(a)
    found = set()
    groups = []
    owners = {}
    for seed in sorted(neighbors):
        if seed in found:
            continue
        stack = [seed]
        found.add(seed)
        verts = []
        while stack:
            p = stack.pop()
            verts.append(lookup[p])
            owners[p] = len(groups)
            for n in neighbors[p]-found:
                stack.append(n)
                found.add(n)
        groups.append({"vertices":len(verts),"boundsM":[[f(v[i] for v in verts) for i in range(3)]
                         for f in (min,max)],"signedVolumeMm3":0.0,"boundaryEdges":0,
                       "nonmanifoldEdges":0,"inconsistentWindingEdges":0})
    for (a,b), uses in edges.items():
        g = groups[owners[a]]
        g["boundaryEdges"] += uses==1
        g["nonmanifoldEdges"] += uses>2
        g["inconsistentWindingEdges"] += winding[(a,b)]!=0
    for i,j,k in faces:
        a,b,c = points[i],points[j],points[k]
        if quantized[i] not in owners:
            continue
        cross = (b[1]*c[2]-b[2]*c[1],b[2]*c[0]-b[0]*c[2],b[0]*c[1]-b[1]*c[0])
        groups[owners[quantized[i]]]["signedVolumeMm3"] += 1e9 * sum(x*y for x,y in zip(a,cross))/6
    defects = [dict(uses=uses,endpointsM=[lookup[a],lookup[b]])
               for (a,b),uses in edges.items() if uses!=2]
    return dict(triangles=len(faces),boundsM=bounds,degenerate=degenerate,components=groups,
                defectiveEdges=defects, passClosed=(not degenerate and not defects and not any(winding.values())))


def cut_contours(surface, plane):
    """Measure closed cavity contours in the native triangle surface."""
    pivot = max(range(3), key=lambda axis: abs(plane[axis]))
    axes = [axis for axis in range(3) if axis != pivot]
    graph = defaultdict(set)
    for triangle in surface:
        values = [sum(p[i]*plane[i] for i in range(3)) + plane[3] for p in triangle]
        hits = set()
        for i in range(3):
            j = (i + 1) % 3
            if (values[i] < 0) == (values[j] < 0):
                continue
            t = values[i] / (values[i] - values[j])
            hits.add(tuple(round((triangle[i][axis] + t*(triangle[j][axis] - triangle[i][axis])) * 1e8)
                           for axis in axes))
        if len(hits) == 2:
            first, second = hits
            graph[first].add(second)
            graph[second].add(first)
    remaining = set(graph)
    loops = []
    open_vertices = sum(len(neighbors) != 2 for neighbors in graph.values())
    while remaining:
        first = min(remaining)
        stack, component = [first], {first}
        while stack:
            point = stack.pop()
            unseen = graph[point] - component
            component.update(unseen)
            stack.extend(unseen)
        remaining.difference_update(component)
        if len(component) < 3 or any(len(graph[point]) != 2 for point in component):
            continue
        points, visited = [first], {first}
        previous, point = first, min(graph[first])
        while point not in visited:
            points.append(point)
            visited.add(point)
            following, = graph[point] - {previous}
            previous, point = point, following
        if point != first or visited != component:
            raise ValueError("Closed mesh section failed to trace a simple polygon")
        pairs = list(zip(points, points[1:] + points[:1]))
        moments = [(a[0]*b[1]-a[1]*b[0], a, b) for a, b in pairs]
        twice_area = sum(c for c, _, _ in moments)
        if abs(twice_area) < 1:
            continue
        xyz = [0.0, 0.0, 0.0]
        for k, axis in enumerate(axes):
            xyz[axis] = sum(c*(a[k]+b[k]) for c, a, b in moments) * 1e-8 / (3*twice_area)
        xyz[pivot] = -(plane[3] + sum(plane[axis]*xyz[axis] for axis in axes)) / plane[pivot]
        area = abs(twice_area) * 0.5 * 1e-10 / abs(plane[pivot])
        loops.append((points, {"centroidM": xyz, "areaMm2": area}))

    def contains(polygon, point):
        x, y = point
        inside = False
        for p, q in zip(polygon, polygon[1:] + polygon[:1]):
            if (p[1] > y) != (q[1] > y):
                inside ^= x < p[0] + (q[0] - p[0]) * (y - p[1]) / (q[1] - p[1])
        return inside

    cavities = [meta for polygon, meta in loops
                if sum(contains(outer, polygon[0]) for outer, other in loops
                       if other["areaMm2"] > meta["areaMm2"]) % 2]
    return {"openVertices": open_vertices, "wallAndCavityContourCount": len(loops), "cavities": cavities, "loops": [{**meta, "planePointsM": [[v*1e-8 for v in p] for p in polygon]} for polygon,meta in loops]}


def field_read(path):
    raw = path.read_bytes()
    version, encoding, count = unpack_from("<HBxI",raw,4)
    if raw[:4]!=b"SDFB" or version not in (2,3) or encoding!=1:
        raise ValueError(f"Unsupported SDFB layout {path}")
    origin = unpack_from("<3f",raw,12)
    spacing = unpack_from("<3f",raw,24)
    scale = unpack_from("<f",raw,36)[0]
    size = tuple(8*n for n in unpack_from("<3I",raw,40))
    stride = (len(raw)-64)//count
    assert 64 + count*stride == len(raw)
    distances = {}
    for i in range(count):
        start = 64+i*stride
        x,y,z,level = unpack_from("<IIIB",raw,start)
        if level != 0:
            raise ValueError("Expected an unrefined field")
        for j,val in enumerate(unpack_from("<512h",raw,start+64)):
            distances[(x*8+j%8,y*8+j//8%8,z*8+j//64)] = val*scale
    return origin,spacing,scale,size,distances


def heartbeat():
    ATTEMPT.mkdir(parents=True, exist_ok=True)
    (ATTEMPT / "heartbeat.txt").write_text(datetime.now(timezone.utc).isoformat(), encoding="utf-8")


def write_json(path, record, overwrite=False):
    return write_text(path, json.dumps({"copyright":RIGHTS,"license":LICENSE,"licenseIri":LICENSE_IRI,**record},indent=2)+"\n",overwrite=overwrite)


def compile_mesh(variable, mesh, identifier):
    return (f'let {variable} = capability.invoke("hypermedia.manifold.compile_10d",'
            f' {{mesh: {mesh}, entity_iri: "{ASSET_IRI}#{identifier}"}});')


def preflight(vibe):
    forbidden=r'seal_leaf_assembly_10d|compile_vertebrate_anatomy_10d|import_mesh|fovea_cutter|op\s*:\s*"union"|scale\s*:\s*\[\s*-1|anatomy-wave70-[^/"]*\.q42'
    if re.search(forbidden,vibe):
        raise ValueError("Vibe violates approved native operations or vault locality")


def run_source(folder,vibe):
    source=folder/"source.vibe"
    write_text(source,vibe)
    preflight(source.read_text(encoding="utf-8"))
    output=folder/"export"
    hmc=folder/"source-leaf.hmc"
    if not hmc.is_file():
        native(folder,["produce","--profile","files","--quality-profile","production16",
                       "--source",source,"--out",hmc,"--export-dir",output],folder/"produce.log")
    return output


def subtract(a,b):
    return tuple(v-w for v,w in zip(a,b))


def cross(a,b):
    return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])


def dot(a,b):
    return sum(v*w for v,w in zip(a,b))


def intersects_segment_triangle(a,b,u,v,w):
    edge = subtract(b,a)
    side1,side2 = subtract(v,u),subtract(w,u)
    x = cross(edge,side2)
    det = dot(side1,x)
    if abs(det)<1e-15:
        return False
    q = subtract(a,u)
    s = dot(q,x)/det
    if not 1e-8<s<1-1e-8:
        return False
    r = cross(q,side1)
    t = dot(edge,r)/det
    if t<=1e-8 or s+t>=1-1e-8:
        return False
    return 1e-8<dot(side2,r)/det<1-1e-8


def proper_intersections(path, additional=None):
    """Screen strict nonadjacent edge/face crossings on quantized native geometry."""
    raw,vertices,faces,_ = mesh_data(path)
    split=len(faces)
    if additional is not None:
        _,extra_vertices,extra_faces,_ = mesh_data(additional)
        shift=len(vertices)
        extra_indices=[tuple(i+shift for i in face) for face in extra_faces]
        raw=vertices+extra_vertices
        vertices.extend(extra_vertices)
        faces.extend(extra_indices)
    triangles = [tuple(vertices[index] for index in face) for face in faces]
    bounds = [(tuple(min(v[i] for v in t) for i in range(3)),tuple(max(v[i] for v in t) for i in range(3)))
              for t in triangles]
    bins = defaultdict(list)
    found = []
    for i,(lo,hi) in enumerate(bounds):
        cells = list(product(*(range(int(a//.003),int(b//.003)+1) for a,b in zip(lo,hi))))
        earlier = set(j for cell in cells for j in bins[cell])
        for cell in cells:
            bins[cell].append(i)
        if additional is not None and i<split:
            continue
        current = triangles[i]
        for j in earlier:
            if additional is not None and j>=split:
                continue
            other_lo,other_hi = bounds[j]
            if any(a>d or b<c for a,b,c,d in zip(lo,hi,other_lo,other_hi)):
                continue
            if {raw[k] for k in faces[i]} & {raw[k] for k in faces[j]}:
                continue
            other = triangles[j]
            if any(intersects_segment_triangle(a,b,*target)
                   for source,target in ((current,other),(other,current))
                   for a,b in zip(source,source[1:]+source[:1])):
                found.append((i,j))
                if len(found)>=25:
                    return {"properCrossings":found,"stoppedAt25":True}
    return {"properCrossings":found,"stoppedAt25":False}


def read_cbor(stream):
    # QBDL v1 writes a definite-length CBOR footer.
    def take(count):
        data = stream.read(count)
        if len(data) != count:
            raise ValueError("Truncated CBOR footer")
        return data

    header = take(1)[0]
    kind, extra = divmod(header, 32)
    if extra >= 28:
        raise ValueError("Unsupported CBOR header")
    value = extra if extra < 24 else int.from_bytes(take(1 << (extra - 24)), "big")
    if kind == 0:
        return value
    if kind == 1:
        return -1 - value
    if kind == 2:
        return take(value)
    if kind == 3:
        return take(value).decode("utf-8")
    if kind == 4:
        return [read_cbor(stream) for _ in range(value)]
    if kind == 5:
        return {read_cbor(stream): read_cbor(stream) for _ in range(value)}
    if kind == 7 and extra in (20, 21, 22):
        return {20: False, 21: True, 22: None}[extra]
    raise ValueError("Unsupported CBOR type in package index")


def verify_hmc_members(bundle, export, names):
    """Verify native bundle contents against their indexed and exported bytes."""
    verified = {}
    with bundle.open("rb") as stream:
        header = stream.read(64)
        version, flags, count, start, size, total = unpack_from("<HHIQQQ", header, 4)
        if header[:4] != b"QBDL" or version != 1 or total != bundle.stat().st_size or start+size != total:
            raise RuntimeError(f"Invalid QBDL bundle structure: {bundle}")
        stream.seek(start)
        index = io.BytesIO(stream.read(size))
        rows = read_cbor(index)
        entries = {row["key"]:row for row in rows}
        if count != len(entries) or index.tell() != size:
            raise RuntimeError(f"Invalid QBDL member index: {bundle}")
        for name in names:
            key = "outputs/" + name
            row = entries[key]
            offset,length = row["offset"],row["length"]
            if offset < 64 or offset%(4096 if flags & 1 else 64) or offset+length > start:
                raise RuntimeError(f"Invalid QBDL member extent: {key}")
            stream.seek(offset)
            data = stream.read(length)
            digest = sha256(data).hexdigest()
            if digest != bytes(row["sha256"]).hex() or digest != sha(export/name):
                raise RuntimeError(f"QBDL member digest mismatch: {key}")
            verified[key] = digest
    return verified


def identity_from_10d(path):
    raw = path.read_bytes()
    table,count = unpack_from("<II",raw,56)
    sections = {raw[table+24*i]:section_bytes(path,raw[table+24*i]) for i in range(count)}
    mid = sections[15]
    fields = {}
    for row in range(112,len(mid),48):
        kind = unpack_from("<H",mid,row+8)[0]
        section = unpack_from("<I",mid,row+20)[0]
        pos,size = unpack_from("<QQ",mid,row+28)
        fields[kind] = sections.get(section,b"")[pos:pos+size]
    _,nv,nt = unpack_from("<H2xII",sections[1])
    return {"has_holo":fields.get(0x306,b"")[:4]==b"HOLO",
            "has_sdfb":fields.get(0x307,b"")[:4]==b"SDFB" or sections.get(24,b"")[:4]==b"SDFB",
            "has_cbld":fields.get(0x305,b"")[:4]==b"CBLD",
            "has_aref":0x301 in fields,"has_skl2":sections.get(16,b"")[:4]==b"SKL2",
            "mesh_triangle_count":nt,"mesh_vertex_count":nv,
            "fieldKinds":[f"{k:#05x}" for k in sorted(fields)],
            "sectionKinds":[f"{k:#04x}" for k in sorted(sections)]}


def sparql(vault, query):
    result=native(ATTEMPT,["sparql","--vault",vault,"--query",query,"--format","json","--limit",1000])
    return json.loads(result.stdout)["bindings"]


def confirm_identity():
    tests=[]
    for vault,iri,label,part in ONTOLOGY:
        query=f"SELECT ?label WHERE {{ <{iri}> <http://www.w3.org/2000/01/rdf-schema#label> ?label . }}"
        values=[row["?label"].removesuffix("@en") for row in sparql(vault,query)]
        assert label in values,(iri,values)
        tests.append({"vault":pin(vault),"iri":iri,"expected":label,"part":part,"query":query,"labels":values})
    return tests


def prefixes():
    return HEADER+f'''@prefix a: <{NS}> .
@prefix rdfs: <http://www.w3.org/2000/01/rdf-schema#> .
@prefix skos: <http://www.w3.org/2004/02/skos/core#> .
@prefix dct: <http://purl.org/dc/terms/> .
@prefix sh: <http://www.w3.org/ns/shacl#> .
@prefix xsd: <http://www.w3.org/2001/XMLSchema#> .
'''


def quote(value):
    return json.dumps(value,ensure_ascii=False)


def reopen_overlay(run,hmc):
    folder=run/"strict"
    folder.mkdir(exist_ok=True)
    strict=folder/f"{SLUG}.hmc"
    if not strict.is_file():
        native(run,["produce","--reopen",hmc,"--out",strict,"--export-dir",folder/"export",
                    "--present",folder/f"{SLUG}.html"],run/"strict-reopen.log")
    assert sha(hmc)==sha(strict)
    return strict


def preview_overlay(run,hmc,leaf):
    preview=run/"preview"
    if not preview.exists():
        native(run,["preview","--asset",leaf,"--out",preview,"--hmc",hmc,
                    "--asset-key",f"outputs/{SLUG}.10d"],run/"preview.log")
    return preview


def verify_overlay(run):
    result=native(run,["verify-outputs",run/"export"],run/"verify-outputs.log")
    return result


def validate_overlay(run,leaf,metrology):
    bounds = metrology["nativeMesh"]["boundsM"]
    extent = [b-a for a,b in zip(*bounds)]
    leaf_ref = {"source_id":ASSET_IRI,"kind":"q42_assertion"}
    rig = section_bytes(leaf,16)
    version,_,count = unpack_from("<HHH",rig,4)
    assert version==2
    rows = [32+i*64 for i in range(count)]
    assert {rig[row+48] for row in rows}=={0}
    strata = dict(re.findall(r"^  (L[0-6]): (.+)$",(run/"manifest.q42.yaml").read_text(encoding="utf-8"),re.M))
    fields = [
        {"name":"height_or_length_m","value":max(extent),"qudt_unit":"http://qudt.org/vocab/unit/M",
         "claim_basis":"ModelAssumption","references":[leaf_ref]},
        {"name":"body_mass_kg","value":{"status":"unknown","reason":"No donor or measured body mass."},
         "qudt_unit":"http://qudt.org/vocab/unit/KiloGM","claim_basis":"Unknown"},
        {"name":"cortical_bmd_g_cm3","value":{"status":"unknown","reason":"No donor or measured cortical density."},
         "qudt_unit":"http://qudt.org/vocab/unit/GM-PER-CentiM3","claim_basis":"Unknown"},
        {"name":"kinematic_solver_regime","value":{"encoded":0,"name":"ArticulatedRigidBodyDca","joints":count},
         "claim_basis":"Derived","references":[leaf_ref]},
        {"name":"joint_swing_twist_limits","value":{"modeledLimitsRad":[list(unpack_from("<4f",rig,row+16))
                           for row in rows],"observedRangeOfMotion":"unknown"},
         "qudt_unit":"http://qudt.org/vocab/unit/RAD","claim_basis":"ModelAssumption","references":[leaf_ref]},
        {"name":"musculotendon_actuation_pathways","value":{"status":"unknown","reason":"Synthetic maternal gestational-stage reference. Physiological actuation is unmeasured.",
              "encodedActuationPathways":unpack_from("<H",rig,14)[0]},
         "claim_basis":"Unknown","references":[leaf_ref]},
        {"name":"multiscale_strata_l0_l6","value":strata,"claim_basis":"Derived","references":[leaf_ref]},
    ]
    bindings = {p.name:pin(p) for p in (leaf,run/"element.n3",run/"element.shacl.ttl",run/"manifest.q42.yaml",
                                       run/"topology-and-openings.json")}
    ledger = {"subjectClass":"HumanAnatomy","bindings":bindings,"fields":fields,
              "nativeModeledExtentM":extent,"unknown":"Donor age, sex, mass, physiology and true anatomical dimensions."}
    write_json(run/"model-parameter-ledger.json",ledger,overwrite=True)
    formatted=run/"element.n3"
    args = {"subject_class":"HumanAnatomy","asset_10d_path":str(leaf),"fields":fields,
            "data_ttl":formatted.read_text(encoding="utf8"),
            "shapes_ttl":(run/"element.shacl.ttl").read_text(encoding="utf-8")}
    messages = [
        {"jsonrpc":"2.0","id":1,"method":"initialize","params":{"protocolVersion":"2025-03-26",
         "capabilities":{},"clientInfo":{"name":"w83-maternal-trimester-author","version":"1"}}},
        {"jsonrpc":"2.0","method":"notifications/initialized"},
        {"jsonrpc":"2.0","id":2,"method":"tools/call","params":{"name":"synth_validate_model","arguments":args}},
    ]
    env = {**os.environ,"SYNTH_INPUT_ROOT":r"C:\github","SYNTH_OUTPUT_ROOT":str(HERE)}
    result = subprocess.run([str(SYNTH),"mcp"],cwd=HERE,env=env,check=True,timeout=180,
                input="\n".join(map(json.dumps,messages))+"\n",encoding="utf-8",capture_output=True)
    (run/"validate-model.log").write_text(result.stdout+"\n"+result.stderr,encoding="utf-8")
    response = next(doc["result"] for doc in map(json.loads,filter(lambda l:l.startswith("{"),
                    result.stdout.splitlines())) if doc.get("id")==2)
    assert not response.get("isError"),response
    content = response.get("structuredContent") or json.loads(response["content"][0]["text"])
    write_json(run/"native-model-validation-receipt.json",dict(bindings=bindings,nativeMcpValidation=content,validationProjection="Canonical LIMB-ELBOW-JOINTS element.n3 and named SHACL shapes."),overwrite=True)
    assert content["status"]=="pass" and content["populated_required"]==7,content
    assert content["shacl_extension_validation"]["conforms"],content["shacl_extension_validation"]
    assert content["container_10d_inspection"]["crc32c_valid"],content["container_10d_inspection"]
    return content


def vibe_sections(rings):
    return ",\n".join("[" + ",".join("["+",".join(f"{axis:.9f}" for axis in point)+"]"
                       for point in ring) + "]" for ring in rings)





