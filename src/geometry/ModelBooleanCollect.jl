# The faces of a Boolean result, for solids, for sheets and for both together:
# `boolean_volumes!`, `boolean_volumes_multi!` and the OpenCASCADE Booleans of
# the API all come here.

_brep_face_has_curve(S,f,curve)=any(w->any(use->S.ctags[use[1]]==curve,w),f.wires)

# The operands that have an edge of the crossing face where the section runs, and those
# edges.
function _brep_section_owners(solids,sec,tol)
    owners=Int[];owned=Int[]
    for (k,f) in ((sec.oi,sec.fa),(sec.oj,sec.fb))
        S=solids[k]
        for wire in S.faces[f].wires, (e,_,_) in wire
            edge=S.edges[e]
            (_brep_same_curve3d(sec.curve,edge.curve,tol) && _brep_span_on_edge(sec,edge,tol)) ||
                (sec.curve.kind===:bspline && _brep_sec_on_edge(sec.curve,sec.spans,edge,tol)) || continue
            push!(owners,k);push!(owned,e)
            @goto next
        end
        @label next
    end
    return owners,owned
end

# The sections, those along an edge of their operands cut where an edge of a third one on
# the same curve ends.
function _brep_cut_at_other_ends(sections,solids,beside,boxes,reach,tol)
    out=NamedTuple[]
    for sec in sections
        ends=NTuple{3,Float64}[]
        if !isempty(first(_brep_section_owners(solids,sec,tol)))
            box=_brep_curve_box(sec.curve,minimum(first,sec.spans),maximum(last,sec.spans))
            apart(b)=box!==nothing && b!==nothing && _brep_boxes_apart(box,b,reach)
            for k in union(beside[sec.oi],beside[sec.oj])
                (k==sec.oi || k==sec.oj || apart(boxes[k])) && continue
                for e in solids[k].edges
                    (e.curve.kind===:degenerate || apart(_brep_curve_box(e.curve,minmax(e.t0,e.t1)...))) && continue
                    _brep_same_curve3d(sec.curve,e.curve,tol) || continue
                    p,q=_brep_curve_eval(e.curve,e.t0),_brep_curve_eval(e.curve,e.t1)
                    _b3dist(p,q)<=tol || push!(ends,p,q)
                end
            end
        end
        isempty(ends) && (push!(out,sec);continue)
        for (lo,hi) in sec.spans
            cuts=filter(!isnothing,[_brep_curve_param(sec.curve,p,(lo+hi)/2) for p in ends])
            for span in _brep_split_ranges(lo,hi,Float64.(cuts),tol)
                push!(out,merge(sec,(spans=[span],)))
            end
        end
    end
    return out
end

# How the operands `solids` (their faces and edges; `isvol` tells the solids
# from the sheets) meet: the section edges, the splits of every operand's edges,
# and what is drawn on each face. `touched` marks the operands that take part.
function _brep_arrangement(op::Symbol,solids,isvol,caller)
    tol=_BREP_TOL
    N=length(solids)
    mixed=!all(isvol)   # a sheet among the operands
    coinc=NTuple{4,Int}[]
    touches=Tuple{Int,Int,Int,Int,NTuple{3,Float64}}[]
    sections=NamedTuple[]
    touched=falses(N)
    trim_cache=IdDict()
    # what cannot meet is told by boxes
    reach=1e-6+2*_occ_confusion()
    face_boxes=[_BrepBox[_brep_face_box(S,f) for f in S.faces] for S in solids]
    boxes=_BrepBox[(reduce((a,b)->min.(a,b[1]),bs;init=(Inf,Inf,Inf)),
            reduce((a,b)->max.(a,b[2]),bs;init=(-Inf,-Inf,-Inf))) for bs in face_boxes]
    beside=[Int[j for j in 1:N if j!=i && !_brep_boxes_apart(boxes[i],boxes[j],reach)] for i in 1:N]
    for i in 1:N, j in beside[i]
        j>i || continue
        Si=solids[i];Sj=solids[j]
        # what two crossing sheets have in common is a curve, and no part of a
        # common of sheets
        apart=!isvol[i] && !isvol[j] && op===:intersection
        for (fi,fI) in enumerate(Si.faces), (fj,fJ) in enumerate(Sj.faces)
            _brep_boxes_apart(face_boxes[i][fi],face_boxes[j][fj],reach) && continue
            if _brep_faces_coincident(fI.sg,fJ.sg) || _brep_faces_overlap(Si,fI,Sj,fJ,tol)
                push!(coinc,(i,fi,j,fj))
                continue
            end
            (apart || _brep_faces_apart(Si,fI,Sj,fJ,trim_cache)) && continue
            P=_brep_touch_point(fI.sg,fJ.sg)
            P===nothing || (push!(touches,(i,fi,j,fj,P));continue)
            pair=_brep_face_sections(fI,fJ,caller;Sa=Si,Sb=Sj)
            pair===nothing && (push!(coinc,(i,fi,j,fj));continue)
            for s in pair
                spansI=_brep_trim_section(Si,fI,s.pcA,s.closed,tol;
                                          scrv=s.curve)
                spansJ=_brep_trim_section(Sj,fJ,s.pcB,s.closed,tol;
                                          scrv=s.curve)
                # a section along an edge ends where the edge does, and its trace may
                # be a line that runs on around the chart
                hasproperty(s,:range) && !s.closed && (spansI=NTuple{2,Float64}[
                    (max(a,s.range[1]),min(b,s.range[2])) for (a,b) in spansI
                    if min(b,s.range[2])-max(a,s.range[1])>tol])
                merged=_brep_intersect_spans(spansI,spansJ,s.closed,s.pcA,tol,caller)
                isempty(merged) && continue
                # a traced section running along an operand's own edge is
                # that edge: the trim cuts it wherever the trace meets the
                # wire it runs on, so its pieces are one run again
                (s.curve.kind===:bspline &&
                 (_brep_sec_on_face_edge(s.curve,merged,Si,fI,tol) ||
                  _brep_sec_on_face_edge(s.curve,merged,Sj,fJ,tol))) &&
                    (merged=_brep_join_spans(merged,tol))
                s.closed && (merged=_brep_relift_spans(
                    merged,Si,fI,s.pcA,Sj,fJ,s.pcB,tol))
                # One record per span: each runs along an operand's edge or
                # does not.
                for span in _brep_cut_at_edge_ends(merged,s.curve,Si,fI,Sj,fJ,tol)
                    push!(sections,(curve=s.curve,closed=s.closed,pcA=s.pcA,
                                    pcB=s.pcB,oi=i,fa=fi,oj=j,fb=fj,
                                    spans=[span]))
                end
                touched[i]=touched[j]=true
            end
        end
    end
    N>2 && (sections=_brep_cut_at_other_ends(sections,solids,beside,boxes,reach,tol))
    !mixed && op in (:fragments,:union) && _brep_vertex_vertex_touch!(touched,solids,tol)
    # operand edges piercing other operands' faces split those edges
    esplits=[Dict{Int,Vector{Float64}}() for _ in 1:N]
    for i in 1:N
        Si=solids[i];es=esplits[i]
        for (eidx,e) in enumerate(Si.edges)
            e.curve.kind===:degenerate && continue
            ps=Float64[]
            ends=(_brep_curve_eval(e.curve,e.t0),_brep_curve_eval(e.curve,e.t1))
            ebox=_brep_curve_box(e.curve,minmax(e.t0,e.t1)...)
            for j in beside[i], fj in eachindex(face_boxes[j])
                ebox!==nothing && _brep_boxes_apart(ebox,face_boxes[j][fj],reach) && continue
                of=solids[j].faces[fj]
                for t in _brep_edge_face_params(solids[j],e,of,tol)
                    q=_brep_curve_eval(e.curve,t)
                    near=argmin(_b3dist(q,p) for p in ends);gap=_b3dist(q,ends[near])
                    # An edge that only ends on the other operand (the seam of
                    # a sphere resting on a box by its pole) is not split, and
                    # its solid not modified by that.
                    gap>_occ_confusion() && (touched[i]=true)
                    # A tangent contact at an end is found the root of the
                    # rounding away from it: that is the vertex.
                    size=_brep_position_eps(maximum(abs,ends[near]))
                    push!(ps,gap<=max(_BREP_TANGENT_REACH,8sqrt(size)) && _brep_on_surface(of.sg,ends[near],16size) ?
                        Float64(near==1 ? e.t0 : e.t1) : t)
                end
            end
            isempty(ps) || (es[eidx]=sort!(ps))
        end
    end
    contacts=_brep_vertex_contacts!(touched,esplits,solids,coinc,touches,boxes,beside,reach,tol)
    _brep_snap_touch_pierces!(esplits,solids,sections)
    # coincident face pairs imprint each partner's boundary onto the other
    sec_cuts=Dict{Int,Vector{Float64}}()
    onface=Dict{Tuple{Int,Int},Vector{Int}}()
    owners_of=[_brep_section_owners(solids,sec,tol) for sec in sections]
    for (si,sec) in enumerate(sections)
        # a section along an edge meets nothing that the edge does not meet
        isempty(owners_of[si][1]) || continue
        push!(get!(Vector{Int},onface,(sec.oi,sec.fa)),si)
        push!(get!(Vector{Int},onface,(sec.oj,sec.fb)),si)
    end
    imps=[[Dict{Int,Vector{NamedTuple}}() for _ in solids[i].faces]
          for i in 1:N]
    for (i,fi,j,fj) in coinc
        _brep_coinc_imprints_n!(solids,i,fi,j,fj,esplits,sec_cuts,
            get!(Vector{NamedTuple},imps[i][fi],j),sections,onface,tol,caller)
        _brep_coinc_imprints_n!(solids,j,fj,i,fi,esplits,sec_cuts,
            get!(Vector{NamedTuple},imps[j][fj],i),sections,onface,tol,caller)
    end
    # sections whose curve coincides with an operand edge degenerate: the
    # lowest-indexed owning operand's edge becomes the result edge and the
    # other operands' faces receive imprint arcs carrying its key
    esec_imps=[[NamedTuple[] for _ in solids[i].faces] for i in 1:N]
    esec_skip=falses(length(sections))
    for (si,sec) in enumerate(sections)
        owners,owned=owners_of[si]
        isempty(owners) && continue
        esec_skip[si]=true
        # a third operand's edge can coincide with the section line over the
        # same span — it is the same result edge, so it joins the owners and
        # the globally lowest-indexed owner wins; without this both it and
        # the section's own winner would imprint duplicate arcs
        sbox=_brep_curve_box(sec.curve,minimum(first,sec.spans),maximum(last,sec.spans))
        for k in beside[sec.oi]
            (k==sec.oj || (sbox!==nothing &&
                _brep_boxes_apart(sbox,boxes[k],reach))) && continue
            S=solids[k];efound=0
            for tface in S.faces, wire in tface.wires,(eidx,_,_) in wire
                e=S.edges[eidx]
                _brep_same_curve3d(sec.curve,e.curve,tol) || continue
                covers=any(sec.spans) do (lo,hi)
                    pm=_brep_curve_eval(sec.curve,(lo+hi)/2)
                    tp=_brep_curve_param(e.curve,pm,(e.t0+e.t1)/2)
                    tp!==nothing && tp>=min(e.t0,e.t1)-tol &&
                        tp<=max(e.t0,e.t1)+tol
                end
                covers && (efound=eidx;break)
            end
            efound==0 || (push!(owners,k);push!(owned,efound))
        end
        wpos=argmin(owners);w=owners[wpos];weidx=owned[wpos]
        we=solids[w].edges[weidx]
        targets=Tuple{Int,Int,Any}[]
        # a face bounded by this very curve needs no imprint of it
        bounded(k,f)=_brep_face_has_curve(solids[k],solids[k].faces[f],solids[w].ctags[weidx])
        for k in (sec.oi,sec.oj)
            k==w && continue
            kf=k==sec.oi ? sec.fa : sec.fb
            kpc=k==sec.oi ? sec.pcA : sec.pcB
            push!(targets,(k,kf,kpc))
            kp=findfirst(==(k),owners)
            if kp!==nothing
                ke=owned[kp]
                for (tf,tface) in enumerate(solids[k].faces)
                    tf==kf && continue
                    any(wr->any(x->x[1]==ke,wr),tface.wires) || continue
                    push!(targets,(k,tf,nothing))
                end
            end
        end
        # non-endpoint owners are never the section face; every face of a
        # losing non-endpoint owner carrying the edge needs the imprint
        for (k2,oe) in zip(owners,owned)
            (k2==w || k2==sec.oi || k2==sec.oj) && continue
            for (tf,tface) in enumerate(solids[k2].faces)
                any(wr->any(x->x[1]==oe,wr),tface.wires) || continue
                push!(targets,(k2,tf,nothing))
            end
        end
        for (lo,hi) in sec.spans
            subs=_brep_esec_tspans(we,sec.curve,lo,hi,tol)
            subs===nothing && throw(ArgumentError(
                "$caller: a coincident section endpoint does not project " *
                "onto its operand edge"))
            # an end projected within tolerance of the edge's own end is
            # that end (a traced section ends a few 1e-12 past it, which
            # split the edge there)
            elo,ehi=minmax(we.t0,we.t1)
            eptol=tol*max(1.0,abs(elo),abs(ehi))
            snap_end(x)=abs(x-elo)<=eptol ? elo : abs(x-ehi)<=eptol ? ehi : x
            for (sa,sb,ta,tb) in subs
                ta=snap_end(ta);tb=snap_end(tb)
                p1=_brep_curve_eval(sec.curve,sa)
                p2=_brep_curve_eval(sec.curve,sb)
                wlo,whi=minmax(ta,tb)
                whi-wlo>eptol || continue              # they share an end only
                push!(get!(Vector{Float64},esplits[w],weidx),wlo,whi)
                touched[w]=true
                for (k2,oe) in zip(owners,owned)
                    k2==w && continue
                    oer=solids[k2].edges[oe]
                    omid=(oer.t0+oer.t1)/2
                    l1=_brep_curve_param(oer.curve,p1,omid)
                    l2=_brep_curve_param(oer.curve,p2,omid)
                    l1===nothing || l2===nothing || (push!(get!(
                        Vector{Float64},esplits[k2],oe),min(l1,l2),
                        max(l1,l2));touched[k2]=true)
                end
                for (tk,tf,spc) in targets
                    bounded(tk,tf) && continue
                    tface=solids[tk].faces[tf]
                    α=(sb-sa)/(tb-ta);β=sa-α*ta
                    # the section's trace in the edge's parameter, where that is only a
                    # change of scale (between a circle and a spline it is not)
                    scaled=spc!==nothing && all((0.21,0.5,0.83)) do x
                        t=wlo+x*(whi-wlo);P=_brep_curve_eval(we.curve,t)
                        _b3dist(_brep_surface_eval(tface.sg,_brep_pc_eval(spc,α*t+β)...),P)<=100tol*max(1.0,maximum(abs,P))
                    end
                    # a patch of a third operand need not hold the whole span
                    for (plo,phi) in (scaled ? [(wlo,whi)] : _brep_ranges_on(tface.sg,_BrepEdge(we.curve,wlo,whi),tol))
                        pc,neg=scaled ? _brep_pc_reparam(spc,α,β,tol,caller) :
                            _brep_pc_on_surface(tface.sg,we.curve,plo,phi,tol,caller)
                        plo==wlo && phi==whi || push!(esplits[w][weidx],plo,phi)
                        sslo,sshi=neg ? (-phi,-plo) : (plo,phi)
                        _brep_imprint_contacts_n!(solids,tk,tf,w,weidx,pc,neg,
                                                  sslo,sshi,esplits,sec_cuts,
                                                  sections,onface,tol,si)
                        for te in (sslo,sshi)
                            uv=_brep_pc_eval(pc,te)
                            for wire in tface.wires,(e2,_,epc2) in wire
                                e2r=solids[tk].edges[e2]
                                lo2,hi2=minmax(e2r.t0,e2r.t1)
                                tp=_brep_pc_param(epc2,uv,lo2,hi2,10tol)
                                (tp===nothing || tp<=lo2+tol || tp>=hi2-tol) &&
                                    continue
                                push!(get!(Vector{Float64},esplits[tk],e2),tp)
                                touched[tk]=true
                            end
                        end
                        ex_i=findfirst(es->es.wside==w && es.weidx==weidx &&
                                           es.neg==neg && es.pc==pc,
                                       esec_imps[tk][tf])
                        # the other face pair along this edge has drawn it already, with
                        # its own trace of the same curve
                        ex_i===nothing && any(esec_imps[tk][tf]) do es
                            es.wside==w && es.weidx==weidx && es.neg==neg &&
                                any(sp->abs(sp[1]-plo)<tol && abs(sp[2]-phi)<tol,es.spans) &&
                                all((0.0,0.31,1.0)) do x
                                    s=sslo+x*(sshi-sslo)
                                    hypot((_brep_pc_eval(es.pc,s).-_brep_pc_eval(pc,s))...)<=100tol
                                end
                        end && continue
                        if ex_i===nothing
                            push!(esec_imps[tk][tf],
                                  (pc=pc,spans=[(plo,phi)],neg=neg,
                                   wside=w,weidx=weidx,crv=we.curve))
                        else
                            es=esec_imps[tk][tf][ex_i]
                            any(sp->abs(sp[1]-plo)<tol && abs(sp[2]-phi)<tol,
                                es.spans) || push!(es.spans,(plo,phi))
                        end
                    end
                end
            end
        end
    end
    # sections crossing each other on a shared face cut each other there
    _brep_section_crossings!(sec_cuts,sections,esec_skip,tol;solids=solids)
    # and where three operands meet inside their faces
    triples=_brep_section_triple_cuts!(sec_cuts,sections,esec_skip,solids,tol)
    # sections touching a face's boundary are cut where its edge is split
    _brep_section_touch_cuts!(sec_cuts,sections,esec_skip,solids,esplits,tol)
    # section sub-edges, cut at both faces' seam lifts and contact cuts
    sec_edges=NamedTuple[]
    sec_ops=Tuple{Int,Int}[]   # the two operands of each section edge
    secs_pf=[[NamedTuple[] for _ in solids[i].faces] for i in 1:N]
    # fitted-section endpoint anchors — see `_brep_sec_vertex`
    mscale=_brep_anchor_scale(solids)
    for (si,sec) in enumerate(sections)
        esec_skip[si] && continue
        for (lo,hi) in sec.spans
            va=_brep_sec_vertex(solids,sec.oi,sec.oj,
                                esplits[sec.oi],esplits[sec.oj],
                                sec,lo,tol,mscale)
            vb=_brep_sec_vertex(solids,sec.oi,sec.oj,
                                esplits[sec.oi],esplits[sec.oj],
                                sec,hi,tol,mscale)
            _brep_sec_register!(esplits,sec.oi,sec.oj,va,vb)
            cuts=copy(get(sec_cuts,si,Float64[]))
            seamcuts=Tuple{Float64,Int}[]
            for (side,k) in enumerate((sec.oi,sec.oj))
                S=solids[k]
                face=k==sec.oi ? S.faces[sec.fa] : S.faces[sec.fb]
                spc=k==sec.oi ? sec.pcA : sec.pcB
                for t in _brep_pc_seam_cuts(S.edges,face,spc,lo,hi,tol)
                    push!(cuts,t)
                    push!(seamcuts,(t,side))
                end
            end
            # where the section touches a rim, the cut beside its end is that end
            image(t)=_brep_curve_eval(sec.curve,t)
            filter!(t->!any(x->abs(t-x)<=1e-3*(hi-lo) && _b3dist(image(t),image(x))<100tol,(lo,hi)),cuts)
            for (s0,s1) in _brep_split_ranges(lo,hi,cuts,tol)
                a0=s0-lo<tol ? va : _brep_sec_seam_vertex(solids,sec.oi,sec.oj,
                    esplits[sec.oi],esplits[sec.oj],sec,s0,seamcuts,tol,mscale)
                a1=s1-hi>-tol ? vb : _brep_sec_seam_vertex(solids,sec.oi,sec.oj,
                    esplits[sec.oi],esplits[sec.oj],sec,s1,seamcuts,tol,mscale)
                _brep_sec_register!(esplits,sec.oi,sec.oj,a0,a1)
                P0=_brep_triple_at(triples,si,s0,tol)
                P1=_brep_triple_at(triples,si,s1,tol)
                v0=P0===nothing ? _brep_sec_vfix(a0) : P0
                v1=P1===nothing ? _brep_sec_vfix(a1) : P1
                s0=_brep_vertex_param(sec.curve,v0,s0)
                s1=_brep_vertex_param(sec.curve,v1,s1)
                push!(sec_edges,(curve=sec.curve,t0=s0,t1=s1,v0=v0,v1=v1))
                se=length(sec_edges)
                push!(sec_ops,(sec.oi,sec.oj))
                fa=solids[sec.oi].faces[sec.fa]
                fb=solids[sec.oj].faces[sec.fb]
                push!(secs_pf[sec.oi][sec.fa],
                      (se=se,span=(s0,s1),pc=sec.pcA,crv=sec.curve,
                       anc0=a0,anc1=a1,myside=1,
                       fix0=P0===nothing ? _brep_anchor_uv(fa,1,a0) :
                            _brep_triple_uv(fa,P0),
                       fix1=P1===nothing ? _brep_anchor_uv(fa,1,a1) :
                            _brep_triple_uv(fa,P1)))
                push!(secs_pf[sec.oj][sec.fb],
                      (se=se,span=(s0,s1),pc=sec.pcB,crv=sec.curve,
                       anc0=a0,anc1=a1,myside=2,
                       fix0=P0===nothing ? _brep_anchor_uv(fb,2,a0) :
                            _brep_triple_uv(fb,P0),
                       fix1=P1===nothing ? _brep_anchor_uv(fb,2,a1) :
                            _brep_triple_uv(fb,P1)))
            end
        end
    end
    # section endpoints landing on a wire edge split that edge globally
    for i in 1:N
        es=esplits[i];S=solids[i]
        for (fidx,f) in enumerate(S.faces), sf in secs_pf[i][fidx]
            for (tend,anc) in ((sf.span[1],get(sf,:anc0,nothing)),
                               (sf.span[2],get(sf,:anc1,nothing)))
                # Register internal seam anchors as well as span ends.
                # Re-projecting their fitted uv would add a residual-off split.
                myside=get(sf,:myside,0)
                if _brep_anchor_own(myside,anc)
                    anchor=myside==1 ? anc.A : anc.B
                    params=get!(Vector{Float64},es,anchor[2])
                    anchor[3] in params || push!(params,anchor[3])
                    continue
                end
                uv=_brep_wrap_uv(_brep_pc_eval(sf.pc,tend),S.edges,f)
                for wire in f.wires,(eidx,sign,epc) in wire
                    e=S.edges[eidx]
                    lo,hi=minmax(e.t0,e.t1)
                    t=_brep_pc_param(epc,uv,lo,hi,10tol)
                    t===nothing && continue
                    (t>lo+tol && t<hi-tol) || continue
                    push!(get!(Vector{Float64},es,eidx),t)
                    touched[i]=true
                end
            end
        end
    end
    # per-face coincident partner lists for the region keep-table
    coinc_by_face=[Dict{Int,Vector{Tuple{Int,Int}}}() for _ in 1:N]
    for (i,fi,j,fj) in coinc
        push!(get!(Vector{Tuple{Int,Int}},coinc_by_face[i],fi),(j,fj))
        push!(get!(Vector{Tuple{Int,Int}},coinc_by_face[j],fj),(i,fi))
    end
    extra_arcs=map(1:N) do i
        S=solids[i]
        # imprint arcs settle only after every split does — the pieces are
        # indexed by the partner operands' own split tables; degenerate-
        # section arcs come first so covered imprints drop instead of
        # duplicating a carrier
        [begin
                    f=S.faces[fidx]
                    ea=NamedTuple[]
                    by_winner=Dict{Int,Vector{NamedTuple}}()
                    for spec in esec_imps[i][fidx]
                        push!(get!(Vector{NamedTuple},by_winner,spec.wside),
                              spec)
                    end
                    for w in sort!(collect(keys(by_winner)))
                        append!(ea,_brep_esec_arcs(solids[w],S,f,
                                                 by_winner[w],esplits[w],
                                                 w,tol))
                    end
                    # one piece of an edge once, however many sections run along it
                    middle(x)=_brep_pc_eval(x.pc,(x.t0+x.t1)/2)
                    once(list)=NamedTuple[x for (k,x) in enumerate(list) if !any(y->y.key==x.key &&
                        hypot((middle(y).-middle(x))...)<=1e3tol,view(list,1:k-1))]
                    ea=once(ea);arcs=copy(ea)
                    for j in sort!(collect(keys(imps[i][fidx])))
                        append!(arcs,_brep_imprint_arcs(
                            S,solids[j],f,imps[i][fidx][j],esplits[j],
                            secs_pf[i][fidx],j,arcs,tol))
                    end
                    once(arcs)
                end for fidx in eachindex(S.faces)]
    end
    return (;esplits,secs_pf,sec_edges,sec_ops,imps,extra_arcs,coinc_by_face,
            contacts,touched,boxes,beside,reach)
end

# Tell each face that stands for one of another operand (`_brep_block_ranks`) that
# operand and the place its own face would have.
function _brep_stand_in!(faces,replaced,tol)
    run=(-1,0)
    for (i,owner,sg,P,before) in replaced
        run=(before,run[1]==before ? run[2]+1 : 1)
        rank=before+1-1/(run[2]+1)
        fo=findfirst(ks->get(ks,:oi,0)==owner && _brep_on_surface(ks.sg,P,10tol) &&
                         _brep_spec_has_point(ks,P,tol),faces)
        fo===nothing || (faces[fo]=merge(faces[fo],
            (also=vcat(get(faces[fo],:also,Tuple{Int,Float64}[]),[(i,rank)]),)))
    end
    return nothing
end

# The kept face regions of a Boolean of `solids`, of which `sides` masks the
# objects and the tools. Returns `(;kept,sheet_out,touched,paired,merged,ranks)`. Each
# face in `kept` carries `uses::Vector{Tuple{_BrepMask,Int}}`, the result cells next
# to it (a mask of the solids there) with the face's sign in the shell of each;
# `sheet_out` lists the faces that bound no solid. `touched` marks the operands
# that are modified (OpenCASCADE keeps the tags of the others), `paired` the sheets
# that coincide with a face, or a piece of one, of another operand, and `merged`
# tells whether `join` joined any faces or edges of the solids (`:added` joins what
# the tools bring to the faces of the first operand, which stay apart). `ranks` are the
# places of the kept faces in the walks of `_brep_block_ranks`, which also pass the
# faces that a cut or a common drops.
function _brep_collect(op::Symbol,solids,isvol,sides::NTuple{2,_BrepMask},caller;
                       join::Union{Bool,Symbol}=op===:union)
    tol=_BREP_TOL
    N=length(solids);bits=_brep_bit.(1:N);none=_BrepMask(0)
    (;esplits,secs_pf,sec_edges,sec_ops,imps,extra_arcs,coinc_by_face,contacts,
      touched,boxes,beside,reach)=_brep_arrangement(op,solids,isvol,caller)
    mixed=!all(isvol)   # a sheet among the operands
    # Beside a sheet an operand is modified only by a change of a face's domain:
    # curves drawn through a face without cutting it change nothing.
    mixed && fill!(touched,false)
    kept=NamedTuple[];sheet_out=NamedTuple[]
    # curve => (operand, place among its curves as the explorer meets them)
    rank_of=Dict{Int,Tuple{Int,Int}}()
    for (j,S) in enumerate(solids)
        for (place,curve) in enumerate(curve for f in S.faces for curve in _brep_listed_curves(S,f))
            get!(rank_of,curve,(j,place))
        end
    end
    span_of=Dict{Int,NTuple{2,Float64}}(S.ctags[e]=>(ed.t0,ed.t1) for S in solids
                                        for (e,ed) in enumerate(S.edges))
    # where vertices of two operands coincide
    corners=_PointIndex{Int}(_point_index_cell(maximum(S->maximum(p->maximum(abs,p),S.pts;init=1.0),
        solids;init=1.0)))
    for S in solids, (p,t) in zip(S.pts,S.ptags)
        _point_index_add!(corners,p,t)
    end
    function renewed(p)
        first_tag=Ref(0);two=Ref(false)
        _point_index_near(corners,p,_occ_confusion()) do _,t
            first_tag[]==0 ? (first_tag[]=t) : t==first_tag[] || (two[]=true)
        end
        return two[]
    end
    # Fragments keep an operand whose every face, edge and vertex comes through
    # whole (`_brep_uncut_faces`): `rebuilt` collects the others.
    uncut=op===:fragments && !mixed ?
        _brep_uncut_faces(solids,esplits,secs_pf,extra_arcs,beside,tol) : nothing
    rebuilt=falses(N);paired=falses(N)
    # (operand, owner, carrier, point, faces kept before it) of walls another
    # operand's face stands for
    Replaced=Tuple{Int,Int,Any,NTuple{3,Float64},Int}
    replaced=Replaced[]
    # all faces before a cut or a common drops some, with their place in `kept`
    complete=op===:difference || op===:intersection
    whole=NamedTuple[];replaced_whole=Replaced[]
    for i in 1:N
        S=solids[i];es=esplits[i];extras=extra_arcs[i]
        for (fidx,f) in enumerate(S.faces)
            # an operand is geometrically modified when a face carries
            # interior imprint/section arcs or loses a region — a coincident
            # plane without overlapping imprint does not modify it
            !mixed && !isempty(extras[fidx]) && (touched[i]=true)
            joined=NamedTuple[]
            regions,arcs,cycles=_brep_face_regions(
                S,f,i,es,secs_pf[i][fidx],extras[fidx],tol,caller;joined)
            inner_arcs=_brep_inner_arcs(S,f,secs_pf[i][fidx],extras[fidx],regions,arcs,cycles)
            # the order of the pieces, and in which their wires store the arcs
            regions,stored,flipped,_=_brep_face_orders(S,f,regions,arcs,cycles,tol;joined,
                sections=secs_pf[i][fidx],inner=!isempty(inner_arcs),rank=curve->rank_of[curve],renewed,
                span=curve->get(span_of,curve,nothing))
            mixed && !(length(regions)==1 &&
                       _brep_region_is_face(S,arcs,cycles,regions[1])) &&
                (touched[i]=true)
            cofaces=get(coinc_by_face[i],fidx,Tuple{Int,Int}[])
            for (ri,region) in enumerate(regions)
                uv=_brep_region_sample(arcs,cycles,region,tol,caller)
                P=_brep_surface_eval(f.sg,uv[1],uv[2])
                # a region sitting on coincident partner faces is on those
                # solids' boundary — point-in-solid cannot classify them; the
                # partners join the membership labels by normal direction
                same_p=Int[];opp_p=Int[]
                whole_p=uncut!==nothing && uncut[i][fidx] ? i : N+1
                for (oj,ofidx) in cofaces
                    of=solids[oj].faces[ofidx]
                    _brep_point_in_face(solids[oj].edges,of,P,tol) || continue
                    push!(_brep_coinc_sameside(f,of,P) ? same_p : opp_p,oj)
                    uncut!==nothing && uncut[oj][ofidx] && (whole_p=min(whole_p,oj))
                end
                coincident=!isempty(same_p)||!isempty(opp_p)
                coincident && !isvol[i] && (paired[i]=true)
                # The cells on either side of the face: the solids there, and
                # with the sheets on it the operands that decide whether to
                # keep it. A sheet is no cell of its own.
                own=bits[i]
                lin=isvol[i] ? own : none;lout=none
                labin=own;labout=isvol[i] ? none : own
                for (side,ops) in ((1,same_p),(-1,opp_p)), oj in ops
                    b=bits[oj]
                    isvol[oj] && (side>0 ? (lin|=b) : (lout|=b))
                    # both sides of a sheet are on every face it shares
                    (side>0 || !isvol[i]) && (labin|=b)
                    (side<0 || !isvol[i]) && (labout|=b)
                end
                for k in beside[i]
                    (!isvol[k] || _brep_boxes_apart((P,P),boxes[k],reach) ||
                        k in same_p || k in opp_p) && continue
                    _brep_point_in_solid(solids[k],P,tol,caller) || continue
                    b=bits[k];lin|=b;lout|=b;labin|=b;labout|=b
                end
                keep_in=_brep_label_keep(op,labin,sides)
                keep_out=_brep_label_keep(op,labout,sides)
                wires=[ [ (key=arcs[k].key,fwd=fwd,pc=arcs[k].pc,
                           t0=arcs[k].t0,t1=arcs[k].t1,crv=arcs[k].crv,
                           vt0=arcs[k].vt0,vt1=arcs[k].vt1,neg=arcs[k].neg)
                         for (k,fwd) in cycles[c] ] for c in region ]
                # places of the arcs in the cycle, which may run against the face
                spots=[Int[findfirst(==((k,fwd⊻flipped)),cycles[c]) for (k,fwd) in stored[c]]
                       for c in region]
                uses=Tuple{_BrepMask,Int}[]
                if complete
                    first_copy=!coincident ? i : whole_p<=N ? whole_p : minimum(vcat(i,same_p,opp_p))
                    if first_copy==i
                        cells=Tuple{_BrepMask,Int}[(m,s) for (m,s) in ((lin,f.orev),(lout,-f.orev)) if m!=0]
                        push!(whole,(sg=f.sg,wires=wires,uses=cells,oi=i,ruv=uv,stored=spots,
                                     against=flipped,place=0))
                    else
                        push!(replaced_whole,(i,first_copy,f.sg,P,length(whole)))
                    end
                end
                if coincident
                    # the lowest-indexed coincident copy carries the wall,
                    # an uncut face before a piece of a cut one —
                    # the same computation on that operand's own face emits
                    # the identical uses, so non-owners emit nothing
                    owner=whole_p<=N ? whole_p : minimum(vcat(i,same_p,opp_p))
                    if owner!=i
                        # a face that two operands share from the start, whole, is
                        # no change of either
                        uncut!==nothing && uncut[i][fidx] && any(cofaces) do (oj,of)
                            oj==owner && uncut[oj][of] && solids[oj].faces[of].stag==f.stag
                        end || (touched[i]=rebuilt[i]=true)
                        # the owner's piece stands for this one in the image
                        if isvol[i] && isvol[owner]
                            push!(replaced,(i,owner,f.sg,P,length(kept)))
                        elseif !isvol[i]
                            _occ_mark_standin!(sheet_out,kept,owner,i,ri,P,tol)
                        end
                        continue
                    end
                    if !isempty(opp_p) &&
                            (op===:union || op===:intersection)
                        # opposite-normal copies sandwich distinct material —
                        # under fuse/common that seam is internal and drops
                        touched[i]=true;continue
                    end
                    keep_in && push!(uses,(lin,f.orev))
                    keep_out && push!(uses,(lout,-f.orev))
                else
                    keep_in && push!(uses,(lin,f.orev))
                    keep_out && push!(uses,(lout,-f.orev))
                end
                # a wall between two kept cells is internal to the fuse — it
                # carries no result boundary. The cell ops keep both uses:
                # the wall separates two different result pieces
                if isvol[i] && op===:union && length(uses)==2
                    # A containing solid participates even if all its own
                    # boundary faces survive. The fused solid has new identity.
                    for k in 1:N
                        ((lin|lout)&bits[k])!=0 && (touched[k]=true)
                    end
                    empty!(uses)
                end
                isempty(uses) && (touched[i]=rebuilt[i]=true;continue)
                # a face bounding a cell that another operand occupies is a
                # foreign wall inside that operand's solid — e.g. a tool fully
                # contained in the object bounds a cavity of the object's
                # result piece. The container is then modified even though
                # none of its own faces is cut, so it must not be taken for
                # an unmodified (pseudo) operand that keeps its old shell.
                # Beside sheets the walk over the cells finds that.
                if !mixed
                    for (mask,_) in uses, k in 1:N
                        (k==i || (mask&bits[k])==0) && continue
                        (k in same_p || k in opp_p) && continue
                        touched[k]=rebuilt[k]=true
                    end
                end
                spec=(sg=f.sg,stag=f.stag,wires=wires,uses=uses,
                      sgn=uses[1][2],oi=i,ruv=uv,rk=ri,stored=spots,against=flipped)
                isempty(sec_edges) ||
                    (spec=merge(spec,(sev=sec_edges,)))
                # the vertices and curves of other operands that end inside it
                holds(uv)=_brep_spec_holds(spec,uv,tol)
                inner=filter(get(contacts,(i,fidx),NTuple{3,Float64}[])) do Q
                    holds(_brep_wrap_uv(_brep_surface_uv(f.sg,Q),S.edges,f))
                end
                isempty(inner) || (spec=merge(spec,(inner=inner,)))
                emb=filter(ar->holds(_brep_pc_eval(ar.pc,(ar.t0+ar.t1)/2)),inner_arcs)
                isempty(emb) || (spec=merge(spec,(emb=emb,)))
                isempty(inner) && isempty(emb) || (touched[i]=rebuilt[i]=true)
                # A piece of a sheet that a fuse or a common keeps is a face
                # of the result, and bounds no solid.
                if !isvol[i] && (op===:intersection ||
                                 op===:union && length(uses)==2)
                    push!(sheet_out,merge(spec,
                        (uses=Tuple{_BrepMask,Int}[],sgn=1)))
                    continue
                end
                push!(kept,spec)
                complete && (whole[end]=merge(whole[end],(place=length(kept),)))
            end
        end
    end
    # the owner's piece of a wall stands in for operand i's face there when
    # i's image is ordered: its rank lies between those of the faces kept
    # before and after it, and grows along a run of such walls (every face of an
    # exact duplicate is one)
    _brep_stand_in!(kept,replaced,tol)
    _brep_stand_in!(whole,replaced_whole,tol)
    # fuse glues same-domain pieces on one carrier into single faces;
    # fragments/difference keep their imprint splits. Common glues only
    # regions serving the same cell set — a cross-cell merge would erase the
    # shared wall edges that bound each piece's shell. Abutting operands
    # carry coincident rims under distinct operand keys — relabel them onto
    # one canonical key first or the unify cannot see the shared edge and
    # each kept partner emits its own copy (a dangling curve in the shell).
    # Operands that come to share an edge of fragments, and sheets of a union, are
    # both rebuilt around the one curve.
    function weld_rims!(faces;cross=false)
        before=[Set(ar.key for w in s.wires for ar in w) for s in faces]
        faces=_occ_shared_rim_keys(faces,tol;cross)
        for (k,s) in enumerate(faces), w in s.wires, ar in w
            ar.key in before[k] && continue
            touched[s.oi]=rebuilt[s.oi]=true
            for (k2,s2) in enumerate(faces)
                ar.key in before[k2] && (touched[s2.oi]=rebuilt[s2.oi]=true)
            end
        end
        return faces
    end
    if op===:fragments && mixed
        kept=weld_rims!(kept)
    else
        kept=_occ_shared_rim_keys(kept,tol)
    end
    if op===:fragments && !mixed
        # solids touching along an edge share it
        kept=weld_rims!(kept;cross=true)
        # Contact alone modifies no solid (Gmsh 4.15.2: a rod standing on a
        # box, or filling a hole of it, keeps its Volume, Surface, Curve and
        # Point tags; the box is rebuilt around the rod's face).
        for i in 1:N
            rebuilt[i] || !all(uncut[i]) || any(key->key[1]==i,keys(contacts)) ||
                (touched[i]=false)
        end
    end
    # what goes on in one another is joined (`Geometry.OCCBooleanSimplify`)
    op===:union && (sheet_out=weld_rims!(sheet_out))
    merged=false
    if join!==false
        names(faces)=Set(ar.key for s in faces for w in s.wires for ar in w)
        before=(length(kept),names(kept))
        shells=op===:union ? [_brep_shell_bfs(cf,kept) for cf in
            _brep_face_shells(kept,collect(eachindex(kept)),fi->kept[fi].uses[1][2])] : nothing
        added=join===:added
        kept=_brep_unify_union(kept,tol,caller;same_uses=op!==:union && !added,shells,added)
        merged=(length(kept),names(kept))!=before
        _brep_touch_merged_sheets!(touched,sheet_out,tol)
        sheet_out=_brep_unify_union(sheet_out,tol,caller)
    end
    ranks=if op===:union
        Dict{Int,Int}[]
    elseif complete && !merged
        map(_brep_block_ranks(_occ_shared_rim_keys(whole,tol),N)) do rank
            Dict{Int,Int}(whole[f].place=>r for (f,r) in rank if whole[f].place!=0)
        end
    else
        _brep_block_ranks(kept,N)
    end
    return (;kept,sheet_out,touched,paired,merged,ranks)
end

# Is the region the whole face, with its original edges uncut?
function _brep_region_is_face(S,arcs,cycles,region)
    return all(region) do c
        all(cycles[c]) do (k,_)
            key=arcs[k].key
            key isa Tuple && length(key)>=4 && key[1]===:e || return false
            ei=findfirst(==(key[2]),S.ctags)
            ei===nothing && return false
            (key[3],key[4])==minmax(S.edges[ei].t0,S.edges[ei].t1)
        end
    end
end

# A fuse merges sheets on one surface that share an edge: every operand with a
# piece in such a face is modified.
function _brep_touch_merged_sheets!(touched,sheets,tol)
    keys_of=[Set(ar.key for w in s.wires for ar in w) for s in sheets]
    for x in eachindex(sheets), y in x+1:length(sheets)
        isdisjoint(keys_of[x],keys_of[y]) && continue
        _brep_unifiable(sheets[x],sheets[y],tol) || continue
        touched[sheets[x].oi]=touched[sheets[y].oi]=true
    end
end

# The kept faces of a Boolean of volumes.
_brep_collect_volumes(m::GeoModel,op::Symbol,tags::Vector{Int},sides,caller;listing=nothing,
                      join::Union{Bool,Symbol}=op===:union)=
    _brep_with_span_layouts() do
        solids=_BrepSolid[_brep_extract(m,t,caller;listing) for t in tags]
        if op===:union && join===true && length(tags)>=3 && isodd(length(tags))
            tube=Base.inferencebarrier(_brep_swept_tube)(solids)
            tube===nothing || return (kept=tube,touched=trues(length(tags)),merged=true,
                                      ranks=Dict{Int,Int}[])
        end
        return _brep_collect(op,solids,trues(length(tags)),sides,caller;join)
    end
