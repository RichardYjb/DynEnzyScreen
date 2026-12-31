"""Independent offline recheck of counts, weighting and sensitivity. No project imports.
Python 3.10+ and NumPy. python array_checks.py PATH_TO_REPO_OR_ZIP NEW_OUTPUT_DIRECTORY
Only archived arrays are read. All fields and contrasts are in MV/cm.
"""
import csv, io, sys
from pathlib import Path
from itertools import combinations, product
from zipfile import ZipFile
import numpy as np

def arrays(name):
    key='results/phase2_audits/'+name+'.npz'
    if src.is_dir():
        raw=(src/key).read_bytes()
    else:
        with ZipFile(src) as z:
            match=[p for p in z.namelist() if p==key or p.endswith('/'+key)]
            if len(match)!=1: raise ValueError('Expected one copy of '+key)
            raw=z.read(match[0])
    with np.load(io.BytesIO(raw),allow_pickle=False) as a:
        return {k:a[k] for k in a.files}

def save(name,rows):
    with (dest/(name+'.csv')).open('x',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def summarize(ids,bouts):
    if not all(len(bouts[k]) for k in ids):
        return np.full(4,np.nan)
    sets=[bouts[k] for k in ids]
    hh,ee,_,_,_,_=np.vstack(sets).T
    return np.array([np.mean([np.average(a[:,1],weights=a[:,0]) for a in sets]),
                     np.mean([a[:,1].mean() for a in sets]),np.average(ee,weights=hh),ee.mean()])

def groups(arrays):
    return tuple(tuple(sorted(k.removesuffix('_frame') for k in arrays
                              if k.startswith(prefix) and k.endswith('_frame'))) for prefix in ('V70A_', 'DM_'))

def split_bouts(k,rc,ng):
    d,e,angleok=data[k]
    ix=np.flatnonzero(d<=rc)
    if not ix.size: return []
    # Two proximal frames separated by at least ng nonproximal frames start distinct bouts.
    return [(k,i[0],i[-1],len(i),i[angleok[i]]) for i in np.split(ix,np.flatnonzero(np.diff(ix)>ng)+1)
            if angleok[i].any()]

def make_stats(bouts):
    stats={}
    for key,grp in bouts.items():
        d,e,_=data[key]
        stats[key]=np.array([(len(h),e[h].mean(),n,b-a+1,a,b) for k,a,b,n,h in grp],float).reshape(-1,6)
    return stats

def shell(group,bouts,weight):
    es=[]; inn=[]; ws=[]
    for k in group:
        d,e,_=data[k]
        m=sum(len(h) for _,_,_,_,h in bouts[k])
        for _,a,b,n,h in bouts[k]:
            es.extend(e[h]); inn.extend(d[h]<=4.15)
            ws.extend([1./{'frame':1,'equal_run':m,'bout':len(h)}[weight]]*len(h))
    es,inn,ws=map(np.asarray,(es,inn,ws))
    return np.average(es,weights=ws),np.average(inn,weights=ws),np.average(es[inn],weights=ws[inn]),np.average(es[~inn],weights=ws[~inn])

def contrast(category,v,d,arr):
    fr,bo,pfr,pbo=summarize(v,arr)-summarize(d,arr)
    return dict(sample=category,V='|'.join(v),DM='|'.join(d),R_A=r,gap_ns=g/10,
                frame=fr,bout=bo,change=bo-fr,pooled_frame=pfr,pooled_bout=pbo,pooled_change=pbo-pfr)

if __name__=='__main__':
    src,dest=map(Path,sys.argv[1:])
    dest.mkdir(exist_ok=False,parents=True)
    sel=arrays('3u7q_group_b_per_frame')
    ext=arrays('3u7q_extra_noexit_per_frame')
    pla=arrays('pla2g15_2d_dist_ang')
    all_a={**sel,**ext}
    V,D=groups(sel)
    X,Y=groups(all_a)
    assert (len(V),len(D),len(X),len(Y))==(3,3,4,5)
    data={}
    for k in X+Y:
        assert np.array_equal(all_a[k+'_frame'],np.arange(2000))
        a=np.array([all_a[k+'_theta_O_deg'],all_a[k+'_theta_O1_deg']])
        data[k]=(all_a[k+'_dist_A'],all_a[k+'_E_prot_eps4'],((60<=a)&(a<=120)).all(axis=0))
    diam=[]
    for k in X+Y:
        d,e,ok=data[k]
        for s in range(380,450,5):
            hit=d[(d<=4.5)&ok]
            diam.append(dict(run=k,s_A=s/100,hits=len(hit),outer_percent=100*np.mean(hit>s/100)))
    save('radial_splits',diam)
    rows=[];dec=[];dur=[];subsets=[];bounds=[]
    for rc,g in product(range(420,501,5),(1,2,5,10)):
        r=rc/100
        bouts={k:split_bouts(k,r,g) for k in X+Y}
        arr=make_stats(bouts)
        for label,v,d in [('selected',V,D),('additional',*groups(ext)),('expanded',X,Y)]:
            rows.append(contrast(label,v,d,arr))
        for v,d in product(combinations(V,2),combinations(D,2)):
            rows.append(contrast('omit_one_each',v,d,arr))
        if rc!=450: continue
        for typ in ('frame','equal_run','bout'):
            ev,pv,iv,ov=shell(V,bouts,typ)
            ed,pd,idm,od=shell(D,bouts,typ)
            c=(pv-pd)*((iv-ov)+(idm-od))/2
            w=(pv+pd)*(iv-idm)/2+(1-(pv+pd)/2)*(ov-od)
            assert abs(c+w-ev+ed)<1e-10
            dec.append(dict(gap_ns=g/10,weight=typ,V_outer=1-pv,DM_outer=1-pd,V_mean=ev,DM_mean=ed,contrast=ev-ed,composition=c,within=w))
        keep={k:a[(a[:,4]>0)&(a[:,5]<1999)] for k,a in arr.items()}
        bounds.append(contrast('omit_boundary',V,D,keep))
        for name,ids in [('V70A',V),('DM',D)]:
            h,e,n,span,_,_=np.vstack([arr[k] for k in ids]).T
            cov=np.mean((h-h.mean())*(e-e.mean()))
            assert abs(np.average(e,weights=h)-e.mean()-cov/h.mean())<1e-10
            dur.append(dict(gap_ns=g/10,variant=name,hits=int(h.sum()),bouts=len(h),covariance=cov,
                           frame=np.average(e,weights=h),bout=e.mean(),proximal=np.average(e,weights=n),span=np.average(e,weights=span)))
        if g==5:
            for v,d in product(combinations(X,3),combinations(Y,3)):
                subsets.append(contrast('three_each',v,d,arr))
    for name,series in [('grid',rows),('shell_decomposition',dec),('duration',dur),('boundary',bounds),('subsets',subsets)]:
        save(name,series)
    p=[]
    for k in sorted(s[:-5] for s in pla if s.endswith('_dist')):
        a,d=pla[k+'_ang'],pla[k+'_dist']
        ok=(90<=a)&(a<=120)
        for i,j in [(0,350)]+[(x,x+5) for x in range(290,310,5)]:
            m=(i/100<d)&(d<=j/100)
            p.append(dict(run=k,low_open_A=i/100,high_closed_A=j/100,frames=len(a),proximal=int(m.sum()),
                          hits=int((ok&m).sum()),angle_pass_pct=100*ok[m].mean() if m.any() else np.nan,
                          share_of_all_pct=100*(ok&m).mean()))
    save('pla_geometry',p)
    for label,group in [('selected',[q for q in rows if q['sample']=='selected']),
                        ('expanded',[q for q in rows if q['sample']=='expanded']),
                        ('omit_one_each',[q for q in rows if q['sample']=='omit_one_each']),
                        ('three_each',subsets)]:
        val=[q for q in group if np.isfinite(q['change'])]
        counts=[
          sum(q['change']<0 for q in val),sum(q['bout']<0 for q in val),sum(q['frame']*q['bout']<0 for q in val)]
        print(label,'defined',len(val),'of',len(group),'lower / negative endpoint / sign change',*counts)
