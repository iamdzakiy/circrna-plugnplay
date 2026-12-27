"""Optimasi primer Gibson/IVT/BSJ dengan primer3-py (SantaLucia 1998) -- skrip analisis mandiri untuk skripsi."""
import os, sys, json, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import primer3
from src.circrna_pnp import rubric_v21 as r
from src.circrna_pnp.gibson import revcomp
P=dict(mv_conc=50.0,dv_conc=1.5,dntp_conc=0.2,dna_conc=250.0)
def tm(s): return primer3.calc_tm(s,**P)
def gc(s): return 100*sum(c in 'GC' for c in s)/len(s)
def hp(s): return primer3.calc_hairpin(s,**P).dg/1000
def hd(s): return primer3.calc_homodimer(s,**P).dg/1000
def score(s):
    t,g=tm(s),gc(s); pen=abs(t-60.0)
    if g<40: pen+=(40-g)*0.4
    if g>60: pen+=(g-60)*0.4
    if hp(s)<-3: pen+=(-3-hp(s))*2
    if hd(s)<-6: pen+=(-6-hd(s))*2
    if s[-1] not in 'GC': pen+=0.5
    if all(c in 'GC' for c in s[-5:]): pen+=1.0
    return pen
def best(seq_fn, starts, lens):
    cands=[]
    for st in starts:
        for L in lens:
            s=seq_fn(st,L)
            if s: cands.append((score(s),s,st,L))
    cands.sort(key=lambda x:x[0]); return cands[0]
def analyze(antigen_id):
    lib={i['id']:i for i in r.load_antigen_library()}
    it=lib[antigen_id]; orf=it['sequence'] if it['seq_type']=='DNA' else r.reverse_translate(it['sequence'])
    res=r.evaluate_construct(antigen_id,orf); prec=res.precursor_dna
    seg={s['name']:s for s in res.segments}
    S=lambda n:(seg[n]['start']-1,seg[n]['end'])
    ires=S('IRES'); orfp=[v for k,v in seg.items() if k.startswith('ORF_')][0]; orfp=(orfp['start']-1,orfp['end'])
    ha5=S('HA5'); ha3=S('HA3'); t7=S('T7_promoter')
    out=[]
    LENS=range(18,31)
    # Insert F / R: 5' end fixed pada ORF; ekor overhang 22 nt dari urutan nyata
    ov_l=prec[ires[1]-22:ires[1]]
    ov_r=prec[ha3[0]:ha3[0]+22]         # 22 nt hilir ORF pada prekursor (HA3 + E1)
    b=best(lambda st,L:prec[orfp[0]:orfp[0]+L],[0],LENS); out.append(('Gibson_Insert_F','gibson',ov_l.lower()+b[1],b[1]))
    b=best(lambda st,L:revcomp(prec[orfp[1]-L:orfp[1]]),[0],LENS); out.append(('Gibson_Insert_R','gibson',revcomp(ov_r).lower()+b[1],b[1]))
    b=best(lambda st,L:prec[ha3[0]:ha3[0]+L],[0],LENS); out.append(('Gibson_Backbone_F','gibson',b[1],b[1]))
    b=best(lambda st,L:revcomp(prec[ires[1]-L:ires[1]]),[0],LENS); out.append(('Gibson_Backbone_R','gibson',b[1],b[1]))
    b=best(lambda st,L:prec[t7[0]:t7[0]+L],[0],range(22,40)); out.append(('IVT_T7_F','ivt',b[1],b[1]))
    b=best(lambda st,L:revcomp(prec[len(prec)-L:]),[0],range(18,36)); out.append(('IVT_R_E1','ivt',b[1],b[1]))
    # BSJ: R dalam IRES 5' (di luar HA5/HA3), F di ujung 3' ORF
    r_starts=range(ires[0]+5,ires[0]+120,3)
    b=best(lambda st,L:revcomp(prec[st:st+L]),r_starts,LENS); bsjr=b; rs=b[2]; rL=b[3]
    f_starts=range(orfp[1]-130,orfp[1]-30,3)
    b=best(lambda st,L:prec[st:st+L],f_starts,LENS); bsjf=b
    out.append(('BSJ_Divergen_F','validation',bsjf[1],bsjf[1])); out.append(('BSJ_Divergen_R','validation',bsjr[1],bsjr[1]))
    circ_off=seg['E2']['start']-1
    amp=(len(res.circle_dna)-(bsjf[2]-circ_off))+((rs+rL)-circ_off)
    b=best(lambda st,L:prec[st:st+L],range(ires[1]-150,ires[1]-60,3),LENS); out.append(('Konvergen_F','validation',b[1],b[1])); kf=b
    b=best(lambda st,L:revcomp(prec[st:st+L]),range(orfp[0]+40,orfp[0]+120,3),LENS); out.append(('Konvergen_R','validation',b[1],b[1])); kr=b
    b=best(lambda st,L:revcomp(prec[st:st+L]),range(orfp[0]+100,orfp[0]+300,5),[20]); out.append(('Probe_RNaseH_ssDNA','validation',b[1],b[1]))
    rows=[]
    for name,grp,full,bind in out:
        rows.append(dict(name=name,group=grp,seq=full,bind=bind,len_bind=len(bind),gc=round(gc(bind),1),tm=round(tm(bind),1),hp=round(hp(bind),1),hd=round(hd(bind),1)))
    # heterodimer pasangan
    pairs={'Gibson_Insert':('Gibson_Insert_F','Gibson_Insert_R'),'Gibson_Backbone':('Gibson_Backbone_F','Gibson_Backbone_R'),'BSJ':('BSJ_Divergen_F','BSJ_Divergen_R'),'Konvergen':('Konvergen_F','Konvergen_R')}
    D={r_['name']:r_ for r_ in rows}; het={}
    for k,(a,b_) in pairs.items():
        het[k]=dict(dg=round(primer3.calc_heterodimer(D[a]['bind'],D[b_]['bind'],**P).dg/1000,1),dtm=round(abs(D[a]['tm']-D[b_]['tm']),1))
    # BSJ_R tidak boleh tumpang tindih HA5/HA3 (prekursor, 0-based half-open)
    bsjr_span=(rs,rs+rL); ovl=lambda a,b_:not(a[1]<=b_[0] or b_[1]<=a[0])
    assert not ovl(bsjr_span,ha5) and not ovl(bsjr_span,ha3),'BSJ_R overlaps homology arm'
    return dict(antigen=antigen_id,rows=rows,het=het,bsjr_span=[bsjr_span[0]+1,bsjr_span[1]],bsjf_span=[bsjf[2]+1,bsjf[2]+bsjf[3]],amplicon_bsj=amp,
        ha5=[ha5[0]+1,ha5[1]],ha3=[ha3[0]+1,ha3[1]],konv_span=[[kf[2]+1,kf[2]+kf[3]],[kr[2]+1,kr[2]+kr[3]]])
if __name__=='__main__':
    allr={a:analyze(a) for a in ['HBc_tPA_MITD_pUC57','sfGFP_reporter','HBc_konsensus_185aa']}
    json.dump(allr,open('/home/claude/work/build/primer_opt.json','w'),indent=1)
    A=allr['HBc_tPA_MITD_pUC57']
    for x in A['rows']: print(x['name'],x['len_bind'],x['gc'],x['tm'],x['hp'],x['hd'])
    print(A['het'],A['bsjr_span'],A['bsjf_span'],A['amplicon_bsj'],A['ha5'],A['ha3'])
    ok=lambda x:58<=x['tm']<=62 and 40<=x['gc']<=60 and x['hp']>-6 and x['hd']>-6
    for a,v in allr.items(): print(a,sum(ok(x) for x in v['rows']),'/',len(v['rows']))
