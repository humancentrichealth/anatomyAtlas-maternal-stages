# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Freeze the three-stage maternally occupied atlas package."""
from hashlib import sha256
from itertools import product
from pathlib import Path
from struct import unpack_from
import sys,json

import author as a
import local_carriers as local
import measure as m
import native_cut_evidence_measured_depth as review
import native_helpers as h

ROOT=a.ROOT
SLUG,IRI=a.SLUG,a.IRI
REVISION=sys.argv[1] if len(sys.argv)>1 else "native-k"
RUN=ROOT/"depth-r1"
OUT=RUN/"export"
PRIMARY=ROOT/REVISION/"whole"/"export"
BUNDLE=RUN/(SLUG+".hmc")
ATLAS=Path("C:/github/anatomy/working/medical-atlas")
DISPATCH=ATLAS/"production-wave-83-dispatch"
sys.path.insert(0,str(DISPATCH))
from release_sections import examine
from release_native import native_leaf
from review_package import qhash

SCOPE=("Maternal progression at gestational weeks 10, 22 and 38 in a shared metre-scale chart. Includes the gravid "
       "uterine myometrium and amniotic boundary, formed lower uterine segment, occupied endocervix and continuous "
       "vaginal tract, maternal spiral-artery and placental-bed paths, and displaced bowel, bladder and diaphragm.")
OPEN=("Three synthetic adult maternal teaching stations, located by the physical pubic symphysis, umbilical and inferior "
      "xiphoid reference geometry. Fundal coordinates are vertical landmark comparisons, with the GA38 fundus below the "
      "xiphoid in this posture. The cohort fundal-height reference uses a tape measurement. Myometrial values and organ "
      "positions are modeled comparisons. The uterine cavity is presented as a maternal wall-and-fluid teaching model. The finite and separately enclosed maternal arterial routes represent "
      "a small placental sector with relative early narrowing. Vessel inflow crops, endocervical removal and amniotic "
      "slab trims are registered teaching controls. Clinical release remains held pending qualified review.")
REFS=("https://pubmed.ncbi.nlm.nih.gov/27821614/","https://pubmed.ncbi.nlm.nih.gov/27032737/",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC6251668/","https://journals.physiology.org/doi/full/10.1152/japplphysiol.00504.2020")
FMA="http://purl.org/sig/ont/fma/fma"
UB="http://purl.obolibrary.org/obo/UBERON_"
VOCAB={
 "uterus":(h.VAULT_FMA,FMA+"17558","Uterus"),
 "cervix":(h.VAULT_FMA,FMA+"17740","Cervix of uterus"),
 "vagina":(h.VAULT_UBERON,UB+"0000996","vagina"),
 "amnion":(h.VAULT_FMA,FMA+"80223","Amnion"),
 "placenta":(h.VAULT_UBERON,UB+"0001987","placenta"),
 "diaphragm":(h.VAULT_FMA,FMA+"13295","Diaphragm"),
 "bladder":(h.VAULT_FMA,FMA+"15900","Urinary bladder")}
OCCUPIED="tissue-occupied-dissection-interface"

def read(path):return m.read(path)
def q(text):return json.dumps(text,ensure_ascii=False)

def stage_pairing(primary,recipe,trace):
    observations={}
    for ga in a.ORIGIN:
        panel=a.ROOT/"native-c"/f"probe-{ga}"
        reference=panel/"export"/f"probe-{ga}.10d"
        comparison=m.stage_readback(ga,reference,panel/"source.vibe",trace)
        reread=m.stage_readback(ga,primary,recipe,trace)
        gap=abs(comparison["fundalPositionYM"]-reread["fundalPositionYM"])
        assert gap<.000022
        difference={}
        for tag,b in reread["actualVisceralBounds"].items():
            old=comparison["actualVisceralBounds"][tag]
            difference[tag]=max(abs(x-y) for R,S in zip(b,old) for x,y in zip(R,S))
        assert max(difference.values())<.000035
        observations[ga]={**reread,"sameCoordinatePanel":h.pin(reference),
          "sameCoordinateFundusResidualM":gap,"displacedOrganBoundResidualM":difference}
    for ga,obs in observations.items():
        displacement={}
        for k,mm in obs["actualVisceralBounds"].items():
            base=observations[10]["actualVisceralBounds"][k]
            base_ctr=[sum(pair)/2 for pair in zip(*base)]
            ctr=[sum(pair)/2 for pair in zip(*mm)]
            ctr[0]-=a.ORIGIN[ga]
            base_ctr[0]-=a.ORIGIN[10]
            displacement[k]=dict(centerDisplacementM=a.sub(ctr,base_ctr),highestSurfaceYChangeM=mm[1][1]-base[1][1],
               largestLateralExtentChangeM=max(abs(mm[0][0]-a.ORIGIN[ga]),abs(mm[1][0]-a.ORIGIN[ga]))-
                   max(abs(base[0][0]-a.ORIGIN[10]),abs(base[1][0]-a.ORIGIN[10])))
        obs["displacementRelativeToGa10InUntranslatedChart"]=displacement
    return observations

def semantic(selected,states):
    pre=h.prefixes()
    rows=[f'<{IRI}> a a:MaternalTrimesterEngineeringReference .',
          f'<{IRI}> rdfs:label "Maternal trimester progression at GA10, GA22 and GA38" .',
          f'<{IRI}> dct:creator "Timothy Charles Holborn" .',
          f'<{IRI}> dct:rights {q(h.RIGHTS)} .',
          f'<{IRI}> dct:license <{h.LICENSE_IRI}> .',
          f'<{IRI}> a:engineeringScope {q(SCOPE)} .',
          f'<{IRI}> a:openScope {q(OPEN)} .',
          f'<{IRI}> a:clinicalRelease "held-pending-qualified-review" .',
          f'<{IRI}> a:memberKey "outputs/{SLUG}.10d" .',
          f'<{a.CAVITIES["canal"]}> a:compartmentOccupancy "{OCCUPIED}" .',
          f'<{a.CAVITIES["canal"]}> a:hasIntactOccupant <{a.MUCOUS}> .',
          f'<{a.CAVITIES["bed"]}> a:representedCirculation "maternal" .',
          f'<{a.CAVITIES["bed"]}> a:hasSeparateInterface <{a.CAVITIES["amnion"]}> .']
    rows.extend(f'<{IRI}> dct:source <{url}> .' for url in REFS)
    rows.extend(f'<{IRI}> a:hasNamedLumen <{target}> .' for target in a.CAVITIES.values())
    for ga,r in states.items():
        node=IRI+f"#ga{ga}-state"
        rows.extend((f'<{IRI}> a:hasGestationalState <{node}> .',
          f'<{node}> a:gestationalWeek {ga} .',
          f'<{node}> a:fundusComparedToPubisM "{r["fundusRelativeToPubisM"]:.7f}" .',
          f'<{node}> a:fundusComparedToUmbilicusM "{r["fundusRelativeToUmbilicusM"]:.7f}" .',
          f'<{node}> a:fundusComparedToXiphoidM "{r["fundusRelativeToXiphoidM"]:.7f}" .',
          f'<{node}> a:hasIntactOccupant <{a.MUCOUS}> .',
          f'<{node}> a:hasClosedInternalOs true .',
          f'<{node}> a:exhibitsContinuousVaginalEntrance true .'))
        for typ,(vault,term,label) in VOCAB.items():
            part=IRI+f"#ga{ga}-"+typ
            rows.extend((f'<{node}> a:hasPart <{part}> .',f'<{part}> a:relatedAnatomy <{term}> .'))
        for kind,target in a.CAVITIES.items():
            datum=selected[ga,kind]
            carrier=IRI+"#"+Path(datum["member"]).stem
            rows.extend((f'<{node}> a:hasNativeCarrier <{carrier}> .',
              f'<{carrier}> a:partOfCompartment <{target}> .',
              f'<{carrier}> a:sourceSha256 "{datum["sourceSha256"]}" .',
              f'<{carrier}> a:memberKey "outputs/{kind}-ga{ga}.10d" .'))
            if kind=="canal":
                rows.extend((f'<{carrier}> a:compartmentOccupancy "{OCCUPIED}" .',
                  f'<{carrier}> a:nativeIntactSourceSha256 "{datum["intactTissueSourceSha256"]}" .',
                  f'<{carrier}> a:measuredRadialDepthMin "{datum["radialDepth"][0]}" .',
                  f'<{carrier}> a:measuredRadialDepthMax "{datum["radialDepth"][1]}" .',
                  f'<{carrier}> a:measuredRadialDepthBasis {q(datum["measuredRadialDepthBasis"])} .'))
    docs={
      "element.n3":pre+"\n".join(rows)+"\n",
      "element.shacl.ttl":pre+'''a:MaternalStageShape a sh:NodeShape ; sh:targetClass a:MaternalTrimesterEngineeringReference ;
 sh:property a:MaternalRights, a:MaternalStages, a:MaternalTargets .
a:MaternalRights a sh:PropertyShape ; sh:path dct:license ; sh:minCount 1 ; sh:maxCount 1 ; sh:nodeKind sh:IRI .
a:MaternalStages a sh:PropertyShape ; sh:path a:hasGestationalState ; sh:minCount 3 ; sh:maxCount 3 ; sh:nodeKind sh:IRI .
a:MaternalTargets a sh:PropertyShape ; sh:path a:hasNamedLumen ; sh:minCount 3 ; sh:maxCount 3 ; sh:nodeKind sh:IRI .
''',
      "element.rules.n3":pre+'''@forAll <#stage>, <#carrier>, <#target>.
{ <#stage> a:hasNativeCarrier <#carrier> . <#carrier> a:partOfCompartment <#target> . }
=> { <#stage> a:hasRegisteredCompartment <#target> . } .
''',
      "element.shex":h.HEADER+f'''PREFIX a: <{h.NS}>
PREFIX dct: <http://purl.org/dc/terms/>
START = @<MaternalStages>
<MaternalStages> {{ a:hasGestationalState IRI {{3}} ; a:hasNamedLumen IRI {{3}} ; dct:license IRI }}
''',
      "manifest.q42.yaml":h.HEADER+f'''schema: yaml-ld-q42/v2
asset_id: {IRI}
copyright: "{h.RIGHTS}"
license: "{h.LICENSE}"
license_iri: "{h.LICENSE_IRI}"
species: Homo sapiens
geometry_unit: m
strata:
  L0: "Three gestational stages with uterus, local signed walls and displaced organs"
  L1: "Registered SKL2 trimester states and anatomical landmarks"
  L2: "Modeled alternatives for uterine thinning and positioning"
  L3: "Mucus composition unmeasured"
  L4: "Regional maternal spiral-artery and decidual topology"
  L5: "Ecology outside scope"
  L6: L6QuantumPhysics
'''}
    for name,value in docs.items():h.write_text(RUN/name,value)
    parity={}
    for key,(vault,term,label) in VOCAB.items():
        result=h.sparql(vault,f'SELECT ?label WHERE {{ <{term}> <http://www.w3.org/2000/01/rdf-schema#label> ?label . }}')
        assert any(r["?label"].removesuffix("@en").lower()==label.lower() for r in result),(key,result)
        parity[key]=dict(ontology=h.pin(vault),term=term,result=result)
    for key in ("element",SLUG):
        path=RUN/(key+".q42")
        if not path.is_file():
            h.native(RUN,["compile","--source",RUN/"element.n3","--out",path,"--format","n3"],RUN/(key+"-compile.log"))
        stages=h.sparql(path,f'SELECT ?week WHERE {{ <{IRI}> <{h.NS}hasGestationalState> ?s . ?s <{h.NS}gestationalWeek> ?week . }}')
        contents=h.sparql(path,f'SELECT ?t WHERE {{ <{a.CAVITIES["canal"]}> <{h.NS}compartmentOccupancy> ?t . }}')
        rights=h.sparql(path,f'SELECT ?r ?l WHERE {{ <{IRI}> <http://purl.org/dc/terms/rights> ?r . <{IRI}> <http://purl.org/dc/terms/license> ?l . }}')
        carriers=h.sparql(path,f'SELECT ?carrier ?target WHERE {{ ?carrier <{h.NS}partOfCompartment> ?target . }}')
        assert len(stages)==3 and len(carriers)==9 and contents[0]["?t"]==OCCUPIED and rights[0]["?l"]==h.LICENSE_IRI
        depths=h.sparql(path,f'SELECT ?week ?d WHERE {{ ?s <{h.NS}gestationalWeek> ?week . ?s <{h.NS}hasNativeCarrier> ?carrier . ?carrier <{h.NS}measuredRadialDepthMax> ?d . }}')
        assert {int(r["?week"]):float(r["?d"]) for r in depths}=={ga:selected[ga,"canal"]["radialDepth"][1] for ga in a.ORIGIN}
        parity[key]=dict(vault=h.pin(path),stages=stages,occupied=contents,rights=rights,carriers=carriers,measuredNativeRadialDepth=depths)
    h.write_json(RUN/"semantic-parity.json",parity)
    return list(docs)+["element.q42",SLUG+".q42"]

def rig(primary,states):
    body=h.section_bytes(primary,16)
    lex=h.section_bytes(primary,8)
    total=unpack_from("<H",body,8)[0]
    assert total==len(a.joints()) and body[:4]==b"SKL2"
    nodes=[]
    for i,(iri,parent,angles) in enumerate(a.joints()):
        at=32+64*i
        actual,peer=unpack_from("<QH",body,at)
        limits=unpack_from("<4f",body,at+16)
        assert actual==qhash(iri) and peer==(65535 if parent is None else parent)
        assert max(abs(x-y) for x,y in zip(limits,angles))<1.e-6
        if iri in a.CAVITIES.values():assert iri.encode() in lex
        nodes.append(dict(iri=iri,parentIndex=None if peer==65535 else peer,byteOffset=at,limitsRad=limits))
    return dict(primary=h.pin(primary),physicalSkl2Sha256=sha256(body).hexdigest(),packedNodeCount=total,rig=nodes,
       metricFundalOrder=[states[n]["fundalPositionYM"] for n in a.ORIGIN],
       sameNativeChartM=[states[n]["translationM"] for n in a.ORIGIN],
       mode="Dated rest-station switching and metric comparison. Mechanical limits are authoring parameters; no tissue deformation simulation is calibrated.")

def legacy():
    p=ATLAS/"production-wave-81/active-release.json"
    row=next(r for r in read(p)["jobs"] if r["job"]==a.JOB)
    regional=read(DISPATCH/"regional-sources.json")["jobs"][a.JOB]
    assert row["assetId"]==regional[1] and regional[0]==81
    pinned={}
    for role,rec in row["files"].items():
        path=Path(rec["path"])
        if not path.is_absolute():path=ATLAS.parent.parent/path
        pinned[role]=h.pin(path,rec["sha256"])
    return dict(activeRegister=h.pin(p),regionalRegister=h.pin(DISPATCH/"regional-sources.json"),
        retainedAssetId=row["assetId"],files=pinned)

def pack():
    RUN.mkdir(exist_ok=True)
    primary=PRIMARY/(SLUG+".10d")
    field=PRIMARY/(SLUG+".sdfb")
    recipe=PRIMARY.parent/"source.vibe"
    native=native_leaf(primary)
    assert native["triangles"]>=6000 and native["innerSdfbSha256"]==h.sha(field)
    surface=h.topology(primary)
    assert surface["passClosed"],surface["defectiveEdges"]
    intersections=h.proper_intersections(primary)
    assert not intersections["properCrossings"],intersections
    sample_source=PRIMARY/"whole-56-signed-sampling-surface.10d"
    sampling_topology=h.topology(sample_source)
    sampling_crossings=h.proper_intersections(sample_source)
    assert sampling_topology["passClosed"] and not sampling_crossings["properCrossings"]

    landmarks=read(PRIMARY.parent/"registered-native-stations.json")
    stages=stage_pairing(primary,recipe,landmarks["spiralRoutes"])
    roles=m.surfaces(primary,recipe)
    selected={}
    for ga,kind in product(a.ORIGIN,a.CAVITIES):
        selected[ga,kind]=review.inspect(kind,ga,REVISION,primary,roles)
        print(ga,kind,selected[ga,kind]["genuineLumenTriangles"],flush=True)
    for ga in a.ORIGIN:
        rec=selected[ga,"canal"]
        stages[ga]["lumenOccupancy"]["measuredRadialDepth"]={k:rec[k] for k in (
            "radialDepth","radialDepthRayCount","radialDepthOriginM","actualRadialClearanceMm",
            "minimumDirectionalOccupancy","measuredRadialDepthBasis","independentNativeDepthEvidence")}
    retain=legacy()
    comparison=RUN/"native-maternal-stage-morphometry.json"
    h.write_json(comparison,dict(primary=h.pin(primary),metreScale="Only X translation separates stages",
       sourceReferences=REFS,stages=stages,retainedRegional=retain))
    physical=RUN/"topology-and-openings.json"
    evidence=dict(primary=h.pin(primary),wholeField=h.pin(field),nativeLeaf=native,nativeMesh=surface,
       nativeIntersectionScreen=intersections,actualGeometryComparison=h.pin(comparison),
       primary56SamplingSurface=h.pin(sample_source),primary56SamplingTopology=sampling_topology,
       primary56SamplingCrossings=sampling_crossings,
       primary56SamplingBasis="Coarser native stations from the same editable contours provide the companion 56-grid sampling surface. Branch-calibre transits are adjudicated on the full detailed mesh and local fields. Exact cohort metrology uses the full-detail inline mesh, and independently registered regional fields qualify the cut picks.",
       clinicalRelease="held-pending-qualified-review",targetReviews={f"ga{ga}-{kind}":row for (ga,kind),row in selected.items()},
       scope="Only the mounted regional cuts qualify named compartments. Exact primary control planes retain whole-chart structure and their observed raw indices.",
       intactCanalClass=OCCUPIED)
    h.write_json(physical,evidence)
    skeletal=RUN/"maternal-trimester-skl2-witness.json"
    h.write_json(skeletal,rig(primary,stages))
    semantics=semantic(selected,stages)
    bindings=[]
    sources=[PRIMARY]+[review.local_path(ga,what,REVISION) for ga,what in product(a.ORIGIN,("amnion","canal","intact","bed"))]
    for src in sources:
        for ext in ("*.10d","*.sdfb","scored/*.json","controls/*.json"):
            bindings.extend((p.relative_to(src).as_posix(),p) for p in sorted(src.glob(ext)))
        bindings.append(("authoring/"+src.parent.name+".vibe",src.parent/"source.vibe"))
    for ga in a.ORIGIN:
        panel=a.ROOT/"native-c"/f"probe-{ga}"
        bindings.append((f"registered-panels/maternal-ga{ga}-same-scale.10d",panel/"export"/f"probe-{ga}.10d"))
    bindings.extend((k,RUN/k) for k in [*semantics,comparison.name,physical.name,skeletal.name,"semantic-parity.json"])
    bindings.append(("source-evidence/native-mucus-normalized-depth.json",review.DEPTH_SOURCE))
    bindings.append(("registered-stations-and-routes.json",PRIMARY.parent/"registered-native-stations.json"))
    refs,inputs=[],[]
    for i,(key,path) in enumerate(bindings):
        kind=path.suffix[1:]
        key_tag=f"retained-{i}"
        inputs.extend(("--input",key_tag,kind,path))
        refs.append(f'{{key:"{key}",kind:"{kind}",input:"{key_tag}"}}')
    assert len({key for key,_ in bindings})==len(bindings)
    repack=RUN/"repack.vibe"
    h.write_text(repack,h.HEADER.replace("# ","// ")+"let mut asset={files:[\n"+",\n".join(refs)+"]};\n")
    if not BUNDLE.is_file():
        h.native(RUN,["produce","--profile","files","--quality-profile","production16","--source",repack,
          "--out",BUNDLE,"--export-dir",OUT,*inputs],RUN/"produce.log")
    members=h.verify_hmc_members(BUNDLE,OUT,[k for k,_ in bindings])
    h.write_json(RUN/"hmc-member-sha256.json",dict(bundle=h.pin(BUNDLE),members=members))
    strict=h.reopen_overlay(RUN,BUNDLE)
    leaf=OUT/(SLUG+".10d")
    preview=h.preview_overlay(RUN,BUNDLE,leaf)
    h.verify_overlay(RUN)
    assert read(RUN/"verify-outputs.log")["overall_technical_status"]=="pass"
    val=h.validate_overlay(RUN,leaf,evidence)
    views={k:h.pin(preview/(v+"-view-assumed.png")) for k,v in (("front","front"),("side","side"),("threeQuarter","three-quarter"))}
    descriptors={r["member"]:r for r in examine(BUNDLE)}
    plane_review={name:dict(member="outputs/controls/"+name+".json",reason=reason) for name,reason in zip(a.EXACT,(
       "The whole exact median cuts central GA22. Two same-frame sagittal companions at X âˆ’0.405 and +0.405 m show GA10 and GA38 with the same absolute Y axis.",
       "Exact whole-chart coronal registration. Individual placenta-bed and amniotic contours are isolated in the separately named offset sections.",
       "Axial Y +0.016 m at the modeled term lower segment. The other time stations share this physical plane."))}
    assert all(descriptors[r["member"]]["wallTriangles"]>=200 for r in plane_review.values())
    artifacts=[]
    target_reviews={}
    for kind,target in a.CAVITIES.items():
        peers=[]
        links=[physical,comparison,skeletal]
        for ga in (22,10,38):
            row=selected[ga,kind]
            desc=descriptors[row["member"]]
            assert desc["sourceSha256"]==row["sourceSha256"] and desc["wallTriangles"]>=200
            info={k:row[k] for k in ("member","sourceSha256","genuineLumenTriangles","excludedBoundaryTriangles","offTargetComponents")}
            info.update(stageGA=ga,boundaryComparison=h.pin(physical))
            links.extend((OUT/row["member"].removeprefix("outputs/"),OUT/f"{kind}-ga{ga}.10d",OUT/f"{kind}-ga{ga}.sdfb"))
            if kind=="canal":
                for key in ("intactPrimarySha256","intactTissueSourceSha256","intactTissueSection","intactTissueIri",
                            "qualifiedIntactTissueTriangles","sameCoordinateInterfaceProof","radialDepth",
                            "measuredRadialDepthBasis","independentNativeDepthEvidence"):
                    info[key]=row[key]
                info.update(intactRegistrationEvidence=h.pin(physical),cutawayReceipt=h.pin(physical))
                links.extend((OUT/f"intact-ga{ga}.10d",OUT/f"intact-ga{ga}.sdfb",
                  OUT/f"mucus-occupancy-ga{ga}.10d",OUT/row["intactTissueSection"].removeprefix("outputs/")))
            peers.append(info)
        target_reviews[target]={**peers[0],"mode":"occupied-interface" if kind=="canal" else "enclosed",
            "counterparts":peers[1:],"artifacts":[h.pin(p) for p in dict.fromkeys(links)]}
    review_files=[physical,comparison,skeletal,*[RUN/k for k in ("hmc-member-sha256.json","semantic-parity.json",
         "native-model-validation-receipt.json","verify-outputs.log","strict-reopen.log","model-parameter-ledger.json")]]
    row=dict(job=a.JOB,assetId=IRI,producer=a.PRODUCER,scope=SCOPE,openScope=OPEN,mode="repaired",packageRoot=ROOT.as_posix(),
        files={k:h.pin(p) for k,p in dict(leaf=leaf,field=leaf.with_suffix(".sdfb"),bundle=BUNDLE,
             elementVault=OUT/"element.q42",structureVault=OUT/(SLUG+".q42")).items()},
        threeViews=views,strictHmc=h.pin(strict),reviewEvidence=[h.pin(f) for f in review_files])
    selection=ROOT/"selection.json"
    handoff=ROOT/"producer-handoff.json"
    h.write_json(selection,dict(rows=[row]),overwrite=True)
    paths=[selection,BUNDLE,strict,repack,preview/"review-receipt.json",*review_files,
       *[Path(x["path"]) for x in views.values()],*[OUT/key for key,_ in bindings],
       *[ROOT/n for n in ("author.py","local_carriers.py","measure.py","native_cut_evidence_measured_depth.py","package_measured_depth.py",
                            "physical.py","cap_geometry.py","native_helpers.py")],
       a.GOLD,a.REFERENCE/"export"/"element.q42",DISPATCH/"wave-roster.json",
       Path(retain["activeRegister"]["path"]),Path(retain["regionalRegister"]["path"]),
       *[Path(x["path"]) for x in retain["files"].values()]]
    h.write_json(handoff,dict(schema="qualia.anatomy.producer-handoff/v1",job=a.JOB,jobIds=[a.JOB],
       assetId=IRI,producer=a.PRODUCER,wave=83,scope=SCOPE,openScope=[OPEN],packageRoot=ROOT.as_posix(),
       canonicalRoot=RUN.as_posix(),status="engineering-candidate",technicalStatus="pass",modelValidationStatus=val["status"],
       reopenMatch=h.sha(BUNDLE)==h.sha(strict),primarySha256=h.sha(leaf),targetReviews=target_reviews,planeReviews=plane_review,
       artifacts=[h.pin(x) for x in dict.fromkeys(paths)]),overwrite=True)
    print(h.pin(selection),h.pin(handoff),flush=True)

if __name__=="__main__":pack()
