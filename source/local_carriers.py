# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Registered native dissection carriers for the three dated maternal stages."""
import os,sys
import author as a
import native_helpers as h

def endpoints(ga):
    top,low,_,_,_,wall,_,_=a.BODY[ga]
    return low+(.016 if ga==10 else .014),top-wall

def trim(profile,lo,hi):
    def where(y):
        for p,q in zip(profile,profile[1:]):
            if p[0][1]<=y<=q[0][1]:
                f=(y-p[0][1])/(q[0][1]-p[0][1])
                return [a.lerp(x,z,f) for x,z in zip(p,q)]
        raise ValueError(("ROI outside parent profile",lo,hi))
    return [where(lo),*[r for r in profile if lo<r[0][1]<hi],where(hi)]

def uterine_profiles(ga):
    top,low,*_=a.BODY[ga]
    lo,hi=endpoints(ga)
    ys=sorted(set([low+(top-low)*f for f,_,_ in a.FRAME]+a.via_station(low,top,70)))
    return [a.outer_ring(ga,y) for y in ys],[a.inner_ring(ga,y) for y in a.via_station(lo,hi,42)]

def parameters(kind,ga):
    x=a.ORIGIN[ga]
    if kind=="amnion":
        lo,hi=endpoints(ga)
        y=lo+(hi-lo)*.784
        cx,cz,*_=a.profile(ga,y)
        if ga==38:
            return ("sagittal-ga38-offset-amniotic-mantle-registered-slab",[1.,0.,0.,-(x+cx)],(x+cx,y,cz+.008))
        return (f"axial-ga{ga}-upper-amniotic-mantle-offset",[0.,1.,0.,-y],(x+cx,y,cz+.008))
    if kind in ("canal","intact"):
        y=(a.BASE[ga]+a.OS[ga])/2+.0011
        ring=a.lower_ring(ga,y,True)
        cx,_,cz=a.mean(ring)
        return (f"axial-ga{ga}-endocervical-"+("intact-mucus" if kind=="intact" else "registered-mucus-removal"),
                [0.,1.,0.,-y],(x+cx,y,cz))
    bx,by=a.bed_origin(ga)
    wx,_,depth,_,_,_=a.BED[ga]
    target=bx-wx*.19
    z=a.posterior(ga,target,by)+depth
    return (f"sagittal-ga{ga}-offset-decidual-spiral-chamber",[1.,0.,0.,-(x+target)],(x+target,by,z))

def sagittal_slab(profiles,lo,hi):
    out=[]
    for x in a.via_station(lo,hi,12):
        anterior=[];posterior=[]
        for ring in profiles:
            hits=[]
            for p,q in zip(ring,ring[1:]+ring[:1]):
                if min(p[0],q[0])<=x<max(p[0],q[0]):
                    factor=(x-p[0])/(q[0]-p[0])
                    hits.append(a.lerp(p,q,factor))
            assert len(hits)==2,(x,len(hits),ring[0][1])
            p,q=sorted(hits,key=lambda p:p[2])
            posterior.append(p);anterior.append(q)
        out.append(posterior+anterior[::-1])
    return out

def local_wall(rows,ga,kind):
    name,plane,seed=parameters(kind,ga)
    if kind=="amnion":
        out,wet=uterine_profiles(ga)
        d={10:.012,22:.024,38:.028}[ga]
        y=seed[1]
        outer=trim(out,y-d,y+d)
        inner=trim(wet,y-d+.0034,y+d-.0034)
        if ga==38:
            x=seed[0]-a.ORIGIN[ga]
            outer=sagittal_slab(outer,x-.024,x+.024)
            inner=sagittal_slab(inner,x-.019,x+.019)
        a.loft(rows,"outer_registered_myometrial_trim",outer,ga,reverse=True)
        a.loft(rows,"retained_amniotic_wall_contour",inner,ga)
        return [("outer_registered_myometrial_trim",a.WALL_COLOR),("retained_amniotic_wall_contour",a.WALL_COLOR)]
    if kind in ("canal","intact"):
        low=a.BASE[ga]+.0018
        high=a.OS[ga]-.0004
        sy=a.INLET[ga]
        sl=a.BASE[ga]
        ss=a.OS[ga]
        full_inner=[a.lower_ring(ga,y,True) for y in a.via_station(sy,sl-.004,17)]+[
           a.lower_ring(ga,y,True) for y in a.via_station(sl-.004,ss,19)[1:]]
        full_outer=[a.lower_ring(ga,y) for y in a.via_station(sy,a.BODY[ga][1],37)]
        inner=trim(full_inner,low+.0010,high-.0010)
        outer=trim(full_outer,low,high)
        a.loft(rows,"endocervical_tissue_trim",outer,ga,reverse=True)
        a.loft(rows,"true_endocervical_contour",inner,ga)
        parts=[("endocervical_tissue_trim",a.WALL_COLOR),("true_endocervical_contour",a.WALL_COLOR)]
        if kind=="intact":
            parts.append((a.mucus(rows,ga),a.MUCUS_COLOR))
        return parts
    bx,by=a.bed_origin(ga)
    wx,wy,depth,disk,rr,span=a.BED[ga]
    # This cut volume is the posterior myometrial underlay. Its cut
    # edges bound the compact high-resolution sign chart without
    # changing the integrated arterial channels or placental wet wall.
    hull=[]
    for i in range(21):
        s=i/10-1
        x=bx+(wx+.0031)*s
        f=max(.46,(1-.86*s*s)**.45)
        ring=[]
        for t in a.PHI:
            margin=.0070 if ga==38 else .0035
            y=by+(wy+margin)*f*a.cos(t)
            if ga==38:
                z=a.posterior(ga,x,y)+depth*.90+(depth*.86+disk*.70)*a.sin(t)
            else:
                z=a.posterior(ga,x,y)+depth*.70+(depth*.63+disk*.54)*a.sin(t)
            ring.append((x,y,z))
        hull.append(ring)
    wall=a.loft(rows,"posterior_myometrial_registered_crop",hull,ga,reverse=True)
    cut,_=a.bed(rows,ga)
    return [(wall,a.WALL_COLOR),*cut]

def build(kind,ga):
    rows=a.opening()
    key,plane,seed=parameters(kind,ga)
    parts=local_wall(rows,ga,kind)
    mesh=a.combine(rows,"local_articulation",parts)
    neutral=a.EXCLUDED if kind=="intact" else a.CAVITIES[kind]
    wall=a.MUCOUS if kind=="intact" else a.WALL
    mode=f"{kind}-ga{ga}"
    refine=None
    if kind=="bed":
        x,y,z=seed
        bounds=(.070,.045,.044) if ga>=22 else (.028,.027,.025)
        refine=[[x+s*dx for x,dx in zip(seed,bounds)] for s in (-1,1)]
    if kind in ("intact","canal"):
        bounds=(.010,.018,.014)
        refine=[[x+s*dx for x,dx in zip(seed,bounds)] for s in (-1,1)]
    a.sign(rows,"sealed",mesh,a.IRI+"#"+key,wall,neutral,n=48,pad=.0012 if kind in ("canal","intact","bed") else .003,refine=refine)
    output={mode+".10d":"sealed.asset",mode+".sdfb":"sealed.field"}
    a.cut(rows,output,"scored/"+key,"sealed.asset",plane)
    if kind=="intact":
        a.loft(rows,"independent_mucus_occupancy",a.mucous_rings(ga),ga,reverse=True)
        rows.append(a.inv("plug_native","manifold.compile_10d",'{mesh:independent_mucus_occupancy,entity_iri:'+a.j(a.MUCOUS)+'}'))
        output[f"mucus-occupancy-ga{ga}.10d"]="plug_native"
    return h.file_bank(rows,output)

if __name__=="__main__":
    kind,ga=sys.argv[1],int(sys.argv[2])
    version=os.environ.get("MATERNAL_RUN","native-b")
    a.pin_run(f"{version}/{kind}-ga{ga}",build(kind,ga))
