# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Wave 59 Template B and Wave 62 gravid atlas chart adapted to GA10, GA22 and GA38."""
from math import atan2, cos, sin, sqrt, exp, pi, hypot
from pathlib import Path
from collections import defaultdict
import json, os, sys
import native_helpers as h

ROOT=Path(__file__).resolve().parent
PROD=ROOT.parents[1]
JOB="MATERNAL-STAGES"
PRODUCER="w83-p2-maternal-stages-t1-t2-t3-complete"
SLUG="maternal-first-second-third-trimester-gravid-uterine-expansion-myometrium-decidua-placental-bed-cervical-canal-and-visceral-displacement-series-skl2"
IRI="urn:qualia:anatomy:medical-atlas:development:maternal:"+SLUG+":r3"
h.SLUG=SLUG
h.ASSET_IRI=IRI
CAVITIES=dict(zip(("amnion","canal","bed"),[IRI+"#"+x for x in (
 "trimester-t1-t2-t3-gravid-amniotic-uterine-cavity","maternal-endocervical-isthmic-canal-lumen",
 "uteroplacental-decidual-spiral-artery-bed-chamber")]))
WALL=IRI+"#gravid-uterine-myometrium"
MUCOUS=IRI+"#endocervical-mucus-plug"
EXCLUDED=IRI+"#unassigned-exact-contours"
ORIGIN={10:-.405,22:0.,38:.405}
PUBIS=0.
UMBILICUS=.184
XIPHOID=.333
GOLD=PROD/"anatomy-wave59/dig-enteric-wall-r2/author.py"
REFERENCE=PROD/"anatomy-wave62/maternal-gravid-uterus-r2/canonical"
DATE={10:"first",22:"second",38:"third"}
# Uterine fundal datum, corporal origin, maximum radii, fundal bend,
# myometrial radial thickness, segment AP thickness, placental indentation.
BODY={
 10:(-.011,-.100,.038,.029,.016,.0077,.0065,.0117),
 22:( .191,-.069,.101,.081,.052,.0071,.00485,.024),
 38:( .319,-.053,.146,.118,.072,.0058,.00255,.028)}
OS={10:-.119,22:-.107,38:-.098}
BASE={10:-.156,22:-.148,38:-.138}
INLET={10:-.233,22:-.227,38:-.221}
# Bladder, transverse colon guide, loops and diaphragm are fitted teaching charts.
VISCERA={
 10:dict(bladder=(0.,-.128,.045),bladderSize=(.031,.027,.027),bowel=(.051,.060,.015),diaphragm=.340),
 22:dict(bladder=(.004,-.150,.080),bladderSize=(.040,.016,.022),bowel=(.083,.213,.025),diaphragm=.352),
 38:dict(bladder=(.009,-.145,.111),bladderSize=(.043,.013,.019),bowel=(.139,.268,-.034),diaphragm=.374)}
EXACT={
 "midsagittal-t1-t2-t3-fundal-elevation-and-cervix":[1.,0.,0.,0.],
 "coronal-gravid-uterus-placental-bed-and-viscera":[0.,0.,1.,0.],
 "axial-third-trimester-lower-uterine-segment":[0.,1.,0.,-.016]}
WALL_COLOR=[.67,.42,.43,1.]
PLACENTA_COLOR=[.56,.28,.29,1.]
MUCUS_COLOR=[.80,.67,.37,1.]
VISCERA_COLOR=[.58,.71,.55,1.]
BONE_COLOR=[.81,.74,.57,1.]
FASCIA_COLOR=[.67,.54,.53,1.]
N=48
COMPACT=False
FRAME=((0.,.18,.24),(.055,.25,.29),(.12,.34,.35),(.18,.50,.50),(.25,.69,.70),(.34,.86,.86),
 (.43,.96,.95),(.53,1.,.999),(.62,.993,.995),(.71,.953,.95),(.80,.865,.85),(.87,.75,.73),
 (.925,.59,.59),(.962,.425,.43),(.982,.286,.29),(.994,.138,.14),(1.,.034,.031))

def add(a,b,k=1.):return tuple(x+k*y for x,y in zip(a,b))
def sub(a,b):return add(a,b,-1.)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]
def norm(x):return sqrt(dot(x,x))
def unit(x):return tuple(y/norm(x) for y in x)
def lerp(a,b,t):return add(a,sub(b,a),t)
def smooth(x):
    x=max(0.,min(1.,x))
    return x*x*(3.-2.*x)
def interp(x, rows):
    if x<=rows[0][0]:return rows[0][1:]
    for lo,hi in zip(rows,rows[1:]):
        if x<=hi[0]:return lerp(lo[1:],hi[1:],(x-lo[0])/(hi[0]-lo[0]))
    return rows[-1][1:]
def frame(x,ga):
    return (x[0]+ORIGIN[ga],x[1],x[2])
def inv(name,op,args):return f'let {name}=capability.invoke("hypermedia.{op}",{args});'
def j(value):return json.dumps(value,separators=(",",":"))
def opening():return [h.HEADER.replace("# ","// "),'requires [capability("capability.invoke")];']
def loft(rows,role,rings,ga,caps=True,reverse=False,strip=False):
    if COMPACT:
        role="field_"+role
        if "spiral" not in role:
            size=len(rings[0])
            angular=max(12,min(24,size))
            angular_indices=[int(i*size/angular) for i in range(angular)]
            rings=[[r[k] for k in angular_indices] for r in rings]
            target=70 if "continuous_gravid_wall" in role else 35 if "amniotic" in role else 32 if "colon" in role else 24
            if len(rings)>target:
                indices={round(i*(len(rings)-1)/(target-1)) for i in range(target)}
                if "continuous_gravid_wall" in role:
                    y=[r[0][1] for r in rings]
                    turn=min(range(len(y)),key=y.__getitem__)
                    indices.update(range(max(0,turn-3),min(len(rings),turn+7)))
                rings=[rings[k] for k in sorted(indices)]
    if reverse:rings=[list(r[::-1]) for r in rings]
    pts=[[[round(x,9) for x in frame(p,ga)] for p in r] for r in rings]
    key=role+"_open" if strip else role
    rows.append(inv(key,"manifold.loft",'{sections:'+j(pts)+',interpolation:"linear",caps:'+j(caps)+'}'))
    if strip:
        rows.append(inv(role,"manifold.realize_instances","{instances:{prototype:"+key+",points:[[0,0,0]]}}"))
    return role

def combine(rows,key,parts):
    encoded=",".join('{key:'+j(k)+',mesh:'+k+',semantic_id:'+j(IRI+"#"+k.replace("_","-"))+',shading:"smooth",color:'+j(c)+'}' for k,c in parts)
    rows.append(inv(key,"manifold.sweep_assembly_profile",'{title:"Maternal metric gestational stations",parts:['+encoded+']}'))
    rows.append(inv(key+"_mesh","manifold.realize_instances","{instances:{prototype:"+key+".mesh,points:[[0,0,0]]}}"))
    return key+"_mesh"

def tags(ga,p):return f"ga{ga}_"+p
def profile(ga,y):
    top,low,rx,rz,drift,*_=BODY[ga]
    s=max(0.,min(1.,(y-low)/(top-low)))
    wx,wz=interp(s,FRAME)
    cx=.0031*sin(pi*s)*max(1.,ga/22.)
    cz= -.021+drift*s+.016*smooth(s/.38)
    return cx,cz,rx*wx,rz*wz,s

def y_ring(y,cx,cz,rx,rz,s,ga,mode="outer"):
    _,low,_,_,_,wall,lower,indent=BODY[ga]
    result=[]
    for i in range(N):
        t=-2*pi*i/N
        w=1.+.047*sin(2*t+.55*s)+.041*cos(3*t-.7*s)+.024*cos(t-.9)
        x=cx+rx*w*cos(t)
        z=cz+rz*w*sin(t)
        if mode=="inner":
            sector=max(0.,-sin(t))
            inset=indent*exp(-((s-.58)/.245)**4)*sector**4.1
            z+=inset
        result.append((x,y,z))
    return result

def outer_ring(ga,y):
    cx,cz,rx,rz,s=profile(ga,y)
    return y_ring(y,cx,cz,rx,rz,s,ga)

def inner_ring(ga,y):
    top,lo,_,_,_,wall,threshold,_=BODY[ga]
    floor=lo+(.016 if ga==10 else .014)
    ceiling=top-wall
    u=(y-floor)/(ceiling-floor)
    scan=min(top-.0001,max(lo+.0001,y+(wall*.18)*(2*u-1)))
    cx,cz,rx,rz,s=profile(ga,scan)
    mantle=threshold+(wall-threshold)*smooth((s-.045)/.38)
    tip_edge=(max(.019,min(1.,u*7.4,(1-u)*12.4)))**.58
    return y_ring(y,cx,cz,max(.00105,(rx-mantle))*tip_edge,
       max(.00105,(rz-mantle))*tip_edge,s,ga,"inner")

def lower_ring(ga,y,inner=False):
    ins=INLET[ga]
    ext=BASE[ga]
    it=OS[ga]
    _,lo,_,_,_,_,_,_=BODY[ga]
    if y<=ext:
        t=max(0.,(y-ins)/(ext-ins))
        cx=.0007*sin(t*pi)
        cz=.027-.051*t+.006*sin(pi*t)
        if inner:
            wx=.0069+.0093*sin(pi*t*.77)
            wz=.0028+.0047*sin(pi*t*.84)
        else:
            wx=.0135+.010*sin(pi*t*.71)
            wz=.0076+.0051*sin(pi*t*.8)
    else:
        t=min(1.,(y-ext)/(it-ext))
        cx=0.
        cz=-.024+.006*sin(.75*pi*t)
        if inner:
            wx=(.0032+.00185*sin(pi*t))*(.20 if t>=.9999 else 1.)
            wz=(.0023+.00152*sin(pi*t))*(.27 if t>=.9999 else 1.)
        elif y<=it:
            wx=.023-.0058*t
            wz=.0118+.0036*t
        else:
            blend=smooth((y-it)/(lo-it))
            x,z,rx,rz,s=profile(ga,lo)
            cx=cx+(x-cx)*blend
            cz=cz+(z-cz)*blend
            wx=.0172+(rx-.0172)*blend
            wz=.0154+(rz-.0154)*blend
    folded=[]
    for i in range(N):
        t=-2*pi*i/N
        ridges=1+(.071 if inner else .038)*cos(5*t+.36*sin(y*42.))
        folded.append((cx+wx*ridges*cos(t),y,cz+wz*ridges*sin(t)))
    return folded

def via_station(a,b,n):
    return [a+(b-a)*k/n for k in range(n+1)]

def tract(rows,ga):
    top,low,*_=BODY[ga]
    os=OS[ga]
    inlet=INLET[ga]
    ext=BASE[ga]
    # The annular introitus is built with exact shared rings. The finite
    # internal os cap and separate amniotic wall preserve gestational closure.
    inner=[lower_ring(ga,y,True) for y in via_station(inlet,ext-.004,17)]+[
       lower_ring(ga,y,True) for y in via_station(ext-.004,os,19)[1:]]
    outer=[lower_ring(ga,y) for y in via_station(inlet,low,37)[:-1]]+[
       outer_ring(ga,y) for y in sorted(set([low+(top-low)*f for f,_,_ in FRAME]+via_station(low,top,70)))]
    collar=[[lerp(p,q,v) for p,q in zip(inner[0],outer[0])] for v in (.30,.67)]
    return loft(rows,tags(ga,"cervicovaginal_continuous_gravid_wall"),inner[::-1]+collar+outer,ga,caps=True,reverse=True)

def amnion(rows,ga,crop=None,outer=False):
    top,low,_,_,_,wall,_,_=BODY[ga]
    lo,hi=crop if crop else (low+(.016 if ga==10 else .014),top-wall)
    rings=[outer_ring(ga,y) if outer else inner_ring(ga,y) for y in via_station(lo,hi,42 if not crop else 22)]
    role=tags(ga,"amnion_local_outer" if outer else "amniotic_wet_wall")
    return loft(rows,role,rings,ga,reverse=outer)

def mucous_rings(ga):
    lo,hi=BASE[ga]+.005,OS[ga]-.0035
    out=[]
    for y in via_station(lo,hi,26):
        f=(y-lo)/(hi-lo)
        factor=(.92-.032*cos(4*pi*f))*(.90+.10*sin(pi*f)**.40)
        ring=lower_ring(ga,y,True)
        cx=sum(p[0] for p in ring)/N
        cz=sum(p[2] for p in ring)/N
        out.append([(cx+factor*(x-cx),y,cz+factor*(z-cz)) for x,y,z in ring])
    return out

def mucus(rows,ga):
    return loft(rows,tags(ga,"occupied_endocervical_mucus"),mucous_rings(ga),ga,reverse=True)

def flexible(centres,widths,depths,hint=(0.,1.,0.),count=24):
    output=[]
    for i,(p,w,d) in enumerate(zip(centres,widths,depths)):
        axis=unit(sub(centres[min(i+1,len(centres)-1)],centres[max(i-1,0)]))
        u=unit(add(hint,axis,-dot(axis,hint)))
        v=cross(axis,u)
        output.append([add(add(p,u,w*cos(2*pi*k/count)*(1.+.035*sin(i*.35))),v,d*sin(2*pi*k/count))
            for k in range(count)])
    return output

def tissue(rows,ga,key,center,size,mode=1,inside=False):
    cx,cy,cz=center
    sx,sy,sz=size
    rr=[]
    for s,f in ((-.998,.060),(-.94,.31),(-.82,.55),(-.65,.72),(-.44,.92),(-.19,.988),
                (.06,1.),(.32,.95),(.55,.81),(.73,.64),(.86,.45),(.95,.27),(.995,.061)):
        rr.append(y_ring(cy+sy*s,cx+.0025*s,cz+mode*.0050*s,sx*f,sz*f,(s+1)/2,ga))
    return loft(rows,tags(ga,key),rr,ga,reverse=not inside)

def bowel(rows,ga):
    cx,cy,cz=VISCERA[ga]["bowel"]
    out=[]
    # Ascending and descending segments sit lateral to the gravid wall.
    # The transverse connector travels above GA10 and GA22, then above
    # and behind the markedly larger term fundus in the selected posture.
    cc={10:(.124,-.060,.117,-.044),22:(.133,-.051,.241,-.030),
        38:(.174,-.025,.334,-.054)}
    rx,low,high,z0=cc[ga]
    guide=[]
    for k in range(89):
        theta=pi*k/88
        xx=rx*cos(theta)*(1+.026*sin(2*theta))
        yy=low+(high-low)*sin(theta)**.72
        zz=z0+(.021-.010*ga/38)*cos(2*theta)
        guide.append((xx,yy,zz))
    width=[.0090*(1+.093*cos(i*1.44)) for i in range(len(guide))]
    out.append((loft(rows,tags(ga,"haustrated_ascending_transverse_descending_colon"),
          flexible(guide,width,[r*.88 for r in width],hint=(0.,0.,1.)),ga,reverse=True),VISCERA_COLOR))
    for side in (-1,1):
        offset={10:.062,22:.071,38:.119}[ga]
        loopz={10:.003,22:-.072,38:-.109}[ga]
        anchor={10:.053,22:.203,38:.245}[ga]
        height={10:.092,22:.074,38:.119}[ga]
        coords=[]
        for i in range(65):
            f=i/64
            wave=3.*pi*f
            xx=side*(offset+.019*sin(wave))
            yy=anchor+height*(f-.50)
            zz=loopz+.019*cos(wave)
            coords.append((xx,yy,zz))
        width=[.0058*(.96+.07*cos(i*.6)) for i in range(len(coords))]
        out.append((loft(rows,tags(ga,("right" if side<0 else "left")+"_mesenteric_bowel_loop"),
              flexible(coords,width,[r*.86 for r in width],hint=(1.,0.,0.)),ga,reverse=True),VISCERA_COLOR))
    return out

def diaphragm(rows,ga):
    yy=VISCERA[ga]["diaphragm"]
    radii=((.08,-1.),(.21,-1.),(.38,-1.),(.56,-1.),(.74,-1.),(.90,-1.),(1.,-.72),(1.018,0.),
           (1.,.72),(.90,1.),(.74,1.),(.56,1.),(.38,1.),(.21,1.),(.08,1.))
    rings=[]
    for r,q in radii:
        contour=[]
        for i in range(N):
            t=-2*pi*i/N
            x=.155*r*cos(t)
            z=.089*r*sin(t)-.003
            dome=.022*exp(-((abs(x)-.055)/.046)**2-(z/.082)**2)-.040*r*r
            contour.append((x,yy+dome+.0018*q,z))
        rings.append(contour)
    return loft(rows,tags(ga,"paired_diaphragmatic_domes"),rings,ga,reverse=True)

def landmarks(rows,ga):
    belly={
      "pubic_symphysis":((0.,-.011,.084),(.014,.012,.008)),
      "umbilical_fascial_recess":((0.,UMBILICUS,.198),(.0102,.0062,.0047)),
      "xiphoid_process":((0.,XIPHOID+.013,.116),(.013,.014,.008))}
    parts=[(tissue(rows,ga,k,p,s),BONE_COLOR if "umbilical" not in k else FASCIA_COLOR) for k,(p,s) in belly.items()]
    for side in (-1,1):
        pts=[(side*x,y,z) for x,y,z in ((.015,-.018,.083),(.041,-.036,.078),(.068,-.057,.060),
             (.087,-.072,.022),(.091,-.066,-.022),(.092,-.036,-.051),(.086,-.014,-.070))]
        dims=[.0071,.008,.0092,.0106,.013,.012,.0098]
        parts.append((loft(rows,tags(ga,("right" if side<0 else "left")+"_pubic_and_ischial_arch"),
               flexible(pts,dims,[.66*r for r in dims],hint=(0.,1.,0.)),ga,reverse=True),BONE_COLOR))
    return parts

BED={
 10:(.014,.011,.00935,.0026,.00057,.0042),
 22:(.034,.021,.0125,.0040,.00087,.0069),
 38:(.045,.027,.0146,.0049,.00113,.0083)}
BS=36
PHI=tuple(2*pi*i/BS for i in range(BS))

def posterior(ga,x,y):
    ring=outer_ring(ga,y)
    hit=[]
    for a,b in zip(ring,ring[1:]+ring[:1]):
        if (a[0]<=x<b[0]) or (b[0]<=x<a[0]):
            hit.append(a[2]+(b[2]-a[2])*(x-a[0])/(b[0]-a[0]))
    if not hit:
        raise ValueError((ga,x,y))
    return min(hit)

def bed_origin(ga):
    top,lo,*_=BODY[ga]
    return -.0017 if ga==10 else -.0054,lo+(top-lo)*.591

def bed_profiles(ga):
    bx,by=bed_origin(ga)
    wx,wy,depth,disk,_,_=BED[ga]
    rings=[]
    for i in range(19):
        s=-1+2*i/18
        x=bx+wx*s
        f=max(.19,sqrt(1-.964*s*s))*(1+.035*cos(i*1.48))
        rr=[]
        for t in PHI:
            y=by+wy*f*cos(t)
            surface=posterior(ga,x,y)
            z=surface+depth+disk*f*sin(t)*(1+.061*cos(4*t+.31*i))
            rr.append((x,y,z))
        rings.append(rr)
    return rings

def mean(r):
    return tuple(sum(p[k] for p in r)/len(r) for k in range(3))

def bed(rows,ga,positive=False):
    source=bed_profiles(ga)
    if COMPACT:
        # The 56-grid overview retains the maternal chamber seat. Its
        # sampling pitch exceeds the individual arterial crop diameters.
        role=loft(rows,tags(ga,"maternal_placental_bed_compact"),source,ga,reverse=positive)
        return [(role,PLACENTA_COLOR)],[]

    gap_stations=(4,9,14)
    at=BS*3//4
    off=1
    slots=set(gap_stations)
    prefix=tags(ga,"spiral")
    pieces=[]
    for k,start in enumerate((0,5,10,15)):
        stop=(4,9,14,18)[k]
        name=prefix+"_"+str(k)+"_lobular_chamber"
        pieces.append(loft(rows,name,source[start:stop+1],ga,caps=False,reverse=positive))
    def face(name,r):
        return loft(rows,name,[r,[mean(r)]*len(r)],ga,caps=False,reverse=positive,strip=True)
    pieces.append(face(prefix+"_lateral_terminal_a",source[0][::-1]))
    pieces.append(face(prefix+"_lateral_terminal_b",source[-1]))
    tracks=[]
    for i in gap_stations:
        a,b=source[i:i+2]
        kj=at-off
        end=at+off
        # Group neighboring roof panels into short native fan strips.
        # Exact fold edges remain fixed while avoiding hundreds of
        # independent Vibe handles in the three-stage signed build.
        for first,last in ((0,kj),(end,BS)):
            for k in range(first,last,3):
                stop=min(k+3,last)
                side=[index%BS for index in range(k,stop+1)]
                rr=[a[j] for j in side]+[b[j] for j in side[::-1]]
                pieces.append(face(prefix+f"_junction_{i:02}_{k:02}",rr))
        aperture=[*a[kj:end+1],*b[kj:end+1][::-1]]
        c=mean(aperture)
        rx,ry,_,_,rr,long=BED[ga]
        guide=[]
        roots=[]
        p0=c
        yz=tuple((p[0]-c[0],p[1]-c[1]) for p in aperture)
        order=[atan2(dy,dx) for dx,dy in yz]
        for u in via_station(.08,1.,20):
            angle=1.5*pi*u+i*.21
            helical=(.00052 if ga==10 else .00112 if ga==22 else .00138)*smooth(u/.40)
            x=c[0]+helical*(cos(angle)-cos(i*.21))
            y=c[1]+helical*(sin(angle)-sin(i*.21))
            z=c[2]-long*u
            point=(x,y,z)
            r=rr*(1+.50*exp(-((u-.12)/.16)**2))
            if ga==10:
                r*=1.-.45*exp(-((u-.52)/.13)**2)
            blend=smooth((u-.06)/.33)
            tube=[]
            for ref,(dx,dy),t in zip(aperture,yz,order):
                tube.append((x+(1-blend)*dx+blend*r*cos(t),y+(1-blend)*dy+blend*r*sin(t),
                            z+(1-blend)*(ref[2]-c[2])))
            guide.append(tube)
            roots.append(point)
        # The aperture edge orientation is opposite the removed chamber patch.
        pieces.append(loft(rows,prefix+f"_arterial_inlet_{i:02}",[aperture,*guide],ga,
            caps=False,reverse=positive,strip=True))
        pieces.append(face(prefix+f"_inlet_crop_{i:02}",guide[-1]))
        tracks.append(dict(port=i,stage=ga,apertureCentreM=frame(c,ga),inflowCropM=frame(roots[-1],ga),
             centerlineM=[frame(p,ga) for p in list(reversed(roots))+[c,add(c,(0,0,1),.0014)]],
             radiusM=rr,portion="maternal spiral segment to decidual/intervillous chamber"))
    return [(name,PLACENTA_COLOR) for name in pieces],tracks

def rectum(rows,ga):
    shift=(ga-10)*.00028
    pts=[(.002,-.213,-.079),(.001,-.189,-.090),(-.004,-.140,-.099),
         (-.009-shift,-.097,-.097),(-.014-shift,-.054,-.089),(-.022-shift,-.022,-.084)]
    rad=[.007,.010,.014,.016,.013,.010]
    return loft(rows,tags(ga,"rectal_and_sigmoid_context"),flexible(pts,rad,[.78*r for r in rad]),ga,reverse=True)

def location_strip(ga):
    b=VISCERA[ga]
    return dict(stageGAWeeks=ga,stageTranslationM=[ORIGIN[ga],0.,0.],pubicSymphysisTopM=PUBIS,
       umbilicalMarkerM=UMBILICUS,xiphoidInferiorReferenceM=XIPHOID,uterineTargetFundusM=BODY[ga][0],
       caudalVaginalEntranceM=INLET[ga],externalOsStationM=BASE[ga],internalOsStationM=OS[ga],
       diaphragmDomeAuthoredDatumM=b["diaphragm"],bladderAuthoredCentreM=b["bladder"],
       basalPlacentalPatch=(bed_origin(ga),BED[ga]))

def stage(rows,ga,include_mucus=True):
    parts=[(tract(rows,ga),WALL_COLOR),(amnion(rows,ga),WALL_COLOR)]
    extra,tracks=bed(rows,ga)
    parts+=extra
    if include_mucus:
        parts.append((mucus(rows,ga),MUCUS_COLOR))
    parts.append((tissue(rows,ga,"deformed_urinary_bladder",VISCERA[ga]["bladder"],VISCERA[ga]["bladderSize"]),VISCERA_COLOR))
    parts.append((tissue(rows,ga,"bounded_urinary_bladder_inner_wall",VISCERA[ga]["bladder"],
                         tuple(r-.0029 for r in VISCERA[ga]["bladderSize"]),inside=True),VISCERA_COLOR))
    parts.append((rectum(rows,ga),VISCERA_COLOR))
    parts+=bowel(rows,ga)
    parts.append((diaphragm(rows,ga),FASCIA_COLOR))
    parts+=landmarks(rows,ga)
    return parts,tracks

def pin_run(folder,program):
    folder=ROOT/folder
    folder.mkdir(parents=True,exist_ok=True)
    h.write_text(folder/"source.vibe",program)
    h.native(folder,["produce","--profile","files","--quality-profile","production16","--source",folder/"source.vibe",
        "--out",folder/"source.hmc","--export-dir",folder/"export"],folder/"produce.log")

def sign(rows,key,mesh,entity,wall,target,n=48,pad=.003,refine=None):
    suffix=",refinement_bounds:"+j(refine) if refine else ""
    rows.append(inv(key,"manifold.seal_sdf_brick_10d",'{mesh:'+mesh+',entity_iri:'+j(entity)+
        ',wall_iri:'+j(wall)+',lumen_iri:'+j(target)+f',resolution:{n},padding:{pad},narrow_band_voxels:4.0'+suffix+'}'))

def cut(rows,bank,key,source,plane):
    index="cut_"+str(len(bank))
    rows.append(inv(index,"manifold.configure_interactive_cutaway",'{source:'+source+',plane_abcd:'+j(plane)+'}'))
    bank[key+".json"]=index+".descriptor"

def joints():
    result=[(IRI,None,[0.,0.,0.,0.])]
    for ga in ORIGIN:
        i=len(result)
        result.append((IRI+f"#ga{ga}-state",0,[0.,0.,0.,0.]))
        for key in ("fundus","lower-uterine-segment","internal-os","bladder-registered-displacement","diaphragm-comparison"):
            result.append((IRI+f"#ga{ga}-"+key,i,[.035,.035,-.035,.035]))
    result.extend((iri,0,[0.,0.,0.,0.]) for iri in CAVITIES.values())
    return result

def rig(rows):
    parts=[]
    for iri,parent,angles in joints():
        edge="" if parent is None else ",parent:"+str(parent)
        parts.append('{iri:'+j(iri)+edge+',swing_twist_rad:'+j(angles)+',solver_regime:0,epistemic_tier:6,confidence_q8:171}')
    rows.append(inv("rigged","kinetics.compile_skl2_rig","{source:sealed.asset,joints:["+','.join(parts)+"]}"))

def base_geometry(mode):
    global COMPACT
    rows=opening()
    all_parts,tracks=[],[]
    ages=(int(mode.removeprefix("probe-")),) if mode.startswith("probe-") else ORIGIN
    for ga in ages:
        parts,paths=stage(rows,ga)
        all_parts+=parts
        tracks+=paths
    mesh=combine(rows,"maternal_stations",all_parts)
    bank={}
    if mode!="whole":
        rows.append(inv("native","manifold.compile_10d",'{mesh:'+mesh+',entity_iri:'+j(IRI+"#native-"+mode)+'}'))
        bank[mode+".10d"]="native"
    else:
        rows.append(inv("full_native_anatomy","manifold.compile_10d",
                        "{mesh:"+mesh+",entity_iri:"+j(IRI)+"}"))
        COMPACT=True
        baking=[]
        for ga in ORIGIN:
            stage_parts,_=stage(rows,ga)
            baking+=stage_parts
        COMPACT=False
        baking_mesh=combine(rows,"sampling_56",baking)
        rows.append("let primary_signed_bake_surface = "+baking_mesh+";")
        rows.append(inv("sealed","manifold.seal_sdf_brick_10d",
                         "{mesh:primary_signed_bake_surface,base_10d:full_native_anatomy,wall_iri:"
                         +j(WALL)+",lumen_iri:"+j(EXCLUDED)+",resolution:56,padding:0.004,narrow_band_voxels:4.0}"))
        rows.append(inv("signed_bake_provenance","manifold.compile_10d",
                        "{mesh:primary_signed_bake_surface,entity_iri:"+j(IRI+"#whole-56-sampling-surface")+"}"))
        rig(rows)
        bank={SLUG+".10d":"rigged.container_10d",SLUG+".sdfb":"sealed.field","whole-56-signed-sampling-surface.10d":"signed_bake_provenance"}
        for key,plane in EXACT.items():
            cut(rows,bank,"controls/"+key,"rigged.container_10d",plane)
        for ga in (10,38):
            cut(rows,bank,f"controls/sagittal-ga{ga}-registered-stage-fundus-and-cervix",
                "rigged.container_10d",[1.,0.,0.,-ORIGIN[ga]])
    return h.file_bank(rows,bank),tracks

if __name__=="__main__" and len(sys.argv)==2:
    mode=sys.argv[1]
    version=os.environ.get("MATERNAL_RUN","native-a")
    program,tracks=base_geometry(mode)
    folder=ROOT/version/mode
    folder.mkdir(parents=True,exist_ok=True)
    h.write_json(folder/"registered-native-stations.json",dict(stages=[location_strip(ga) for ga in ORIGIN],spiralRoutes=tracks))
    pin_run(version+"/"+mode,program)



