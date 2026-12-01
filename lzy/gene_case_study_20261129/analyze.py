"""Audit archived standard-DTW nearest genes, external evidence, and +2 boundary values."""
import os,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.mplconfig'))
sys.dont_write_bytecode=True
import csv,gzip,hashlib,io,json,re,time
from collections import defaultdict
import numpy as np
from scipy.optimize import linear_sum_assignment
from sklearn.metrics import adjusted_rand_score
OLD=ROOT.parent/'biological_validation_20261127'/'go_enrichment_20261124'
TEAM=ROOT.parent.parent


def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()


def dump(p,data):
    p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(data,ensure_ascii=True,indent=2)+'\n',encoding='utf-8')


def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))


def write(name,rows,fields=None):
    p=ROOT/name;p.parent.mkdir(parents=True,exist_ok=True)
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields or list(rows[0]),extrasaction='ignore');w.writeheader();w.writerows(rows)


def number(v):
    try:return float(v)
    except (TypeError,ValueError):return np.nan


def protected():
    result={}
    for directory,dirs,names in os.walk(TEAM):
        dirs[:]=[d for d in dirs if d not in ['.git','.venv','__pycache__','edge_profile','.mplconfig'] and Path(directory)/d!=ROOT]
        for name in names:
            p=Path(directory)/name;result[str(p.relative_to(TEAM))]=sha(p)
    return result


def series_matrix(path):
    text=gzip.open(path,'rt',encoding='utf-8').read() if path.suffix=='.gz' else path.read_text(encoding='utf-8')
    part=text.split('!series_matrix_table_begin',1)[1].split('!series_matrix_table_end',1)[0].strip()
    rows=list(csv.reader(io.StringIO(part),delimiter='\t'))
    ids=[r[0].upper() for r in rows[1:]]
    assert len(ids)==len(set(ids))
    X=np.array([[number(v) for v in r[1:]] for r in rows[1:]])
    title=next(csv.reader([next(v for v in text.splitlines() if v.startswith('!Sample_title\t'))],delimiter='\t'))[1:]
    times=np.array([float(re.search(r'time point (\d+) min',v)[1]) for v in title])
    return ids,times,X


def correlations(x,y,keep=None):
    valid=np.isfinite(x)&np.isfinite(y)
    if keep is not None:valid &=keep
    n=int(valid.sum())
    if n<3 or np.std(x[valid])==0 or np.std(y[valid])==0:return None,n
    return float(np.corrcoef(x[valid],y[valid])[0,1]),n


def annotations():
    platform=read(ROOT.parent/'data/gse3635/platform_annotation.csv')
    info={r['ORF']:dict(gene_id=r['ORF'],platform_symbol=r['Gene'],Process=r['Process'],Function=r['Function'],SGDID=r['SGDID']) for r in platform if r['ORF']}
    entries={}
    raw=ROOT.parent/'go_annotation/results/raw'
    for p in raw.glob('*.json'):
        if p.name.endswith('.meta.json'):continue
        for e in json.loads(p.read_text(encoding='utf-8')).get('results',[]):entries[e['primaryAccession']]=e
    for e in entries.values():
        if e.get('organism',{}).get('taxonId')!=559292:continue
        for group in e.get('genes',[]):
            names=[]
            for field in ['geneName','synonyms','orderedLocusNames','orfNames']:
                values=group.get(field,[])
                if isinstance(values,dict):values=[values]
                names += [v['value'] for v in values]
            for gene in names:
                if gene not in info:continue
                r=info[gene]
                r.setdefault('accessions',set()).add(e['primaryAccession'])
                if group.get('geneName',{}).get('value'):r.setdefault('uniprot_symbols',set()).add(group['geneName']['value'])
                for go in e.get('uniProtKBCrossReferences',[]):
                    if go['database']=='GO':
                        term=next((p['value'] for p in go.get('properties',[]) if p['key']=='GoTerm'),'')
                        r.setdefault('GO',{})[go['id']]=term
    for g,r in info.items():
        symbols=sorted(r.get('uniprot_symbols',set()))
        r['symbol']=symbols[0] if len(symbols)==1 else r['platform_symbol'] or g
        r['symbol_source']='UniProt exact ORF match (2026_04)' if len(symbols)==1 else 'GPL1914 or original ORF'
    return info


def main():
    # Keep the original audit as history; protect files against changes during this run.
    before_path=ROOT/'protected_files_before_current.json'
    before=protected()
    dump(before_path,before)
    meta=json.loads((OLD/'clustering/standard/run.json').read_text())
    pred=read(OLD/'clustering/standard/assignments.csv');ids=[r['gene_id'] for r in pred]
    labels=np.array([int(r['cluster_id']) for r in pred]);idx={g:i for i,g in enumerate(ids)}
    D=np.load(OLD/'clustering/standard/distance_matrix.npy',mmap_mode='r')
    assert sha(OLD/'clustering/standard/distance_matrix.npy')==meta['distance_sha256']
    assert sha(OLD/'clustering/standard/assignments.csv')==meta['assignment_sha256']
    expression=read(OLD/'expression_input.csv');X=np.array([[float(r[f't{t}']) for t in range(0,121,10)] for r in expression]);times=np.arange(0,121,10)
    assert [r['gene_id'] for r in expression]==ids
    raw_ids,raw_times,rawX=series_matrix(ROOT.parent/'data/gse3635/raw/GSE3635_series_matrix.txt.gz')
    rawmap={g:v for g,v in zip(raw_ids,rawX)}
    # Original observed values differ from centered input by a row-constant only.
    for g,i in idx.items():
        residual=X[i]-rawmap[g];valid=np.isfinite(residual)
        assert np.ptp(residual[valid])<1e-12
    info=annotations();symbols={g:r['symbol'] for g,r in info.items()};by_symbol={v:k for k,v in symbols.items()}
    medoids=meta['medoid_gene_ids'];ranks=[];tops=[];rank_lookup={};shortsets={}
    for c,m in enumerate(medoids):
        mi=idx[m];members=sorted([i for i in range(len(ids)) if labels[i]==c and i!=mi],key=lambda i:(D[i,mi],ids[i]))
        shortsets[c]={m,*[ids[i] for i in members[:3]]}
        for rank,i in enumerate(members,1):
            g=ids[i];rr,n=correlations(rawmap[g],rawmap[m])
            row=dict(cluster=c,medoid_id=m,medoid=symbols[m],rank=rank,gene_id=g,symbol=symbols.get(g,g),
                distance=float(D[i,mi]),pearson_with_medoid=rr,observed_points=n,
                plus2_times=';'.join(str(t) for t,v in zip(times,rawmap[g]) if v==2))
            ranks.append(row);rank_lookup[g]=row
            if rank<=3:tops.append(row)
    write('tables/all_gene_distance_ranks.csv',ranks);write('tables/top3_nearest.csv',tops)
    expected=[['RIB3','YTA12','SHM1'],['SRX1','PTH1','STM1'],['PRE4','ZRG8','RPL19B'],['NIC96','YPR196W','LDB7'],['NST1','RSC4','YNL095C']]
    assert [[r['symbol'] for r in tops if r['cluster']==c] for c in range(5)]==expected
    case_specs=[('ELM1','HSL7'),('RPB10','RPA190'),('KIN2','PEX13'),('STM1','RPL27B'),('LSM6','YTA12'),('LSM6','SHM1')]
    case_ids=[(by_symbol[a],by_symbol[b]) for a,b in case_specs]
    external_ids,external_times,externalX=series_matrix(ROOT/'sources/GSE4987_series_matrix.txt.gz')
    external={g:v for g,v in zip(external_ids,externalX)}
    resets=np.r_[0,np.flatnonzero(np.diff(external_times)<=0)+1,len(external_times)]
    assert resets.tolist()==[0,25,50]
    cases=[];loo=[]
    for (sa,sb),(a,b) in zip(case_specs,case_ids):
        row=dict(gene_a=a,symbol_a=sa,gene_b=b,symbol_b=sb,cluster_a=int(labels[idx[a]]),cluster_b=int(labels[idx[b]]),
            rank_a=0 if a in medoids else rank_lookup[a]['rank'],rank_b=0 if b in medoids else rank_lookup[b]['rank'],
            distance_between_pair=float(D[idx[a],idx[b]]))
        row['r_GSE3635'],row['n_GSE3635']=correlations(rawmap[a],rawmap[b])
        row['r_GSE3635_no_t10'],row['n_GSE3635_no_t10']=correlations(rawmap[a],rawmap[b],times!=10)
        for run,start in enumerate([0,25],1):
            t=external_times[start:start+25];x=external[a][start:start+25];y=external[b][start:start+25]
            row[f'r_GSE4987_run0{run}'],row[f'n_GSE4987_run0{run}']=correlations(x,y)
            row[f'r_GSE4987_run0{run}_no105'],row[f'n_GSE4987_run0{run}_no105']=correlations(x,y,t!=105)
            row[f'r_GSE4987_run0{run}_common_grid'],_=correlations(x,y,np.isin(t,times))
        common=set(info[a].get('GO',{}))&set(info[b].get('GO',{}))
        row['shared_GO']=';'.join(g+':'+info[a]['GO'][g] for g in sorted(common))
        cases.append(row)
        for t in times:
            rr,n=correlations(rawmap[a],rawmap[b],times!=t)
            loo.append(dict(pair=sa+'–'+sb,omitted_time=int(t),r=rr,n=n))
    write('tables/case_correlations.csv',cases);write('tables/leave_one_time_out.csv',loo)
    selected=set.union(*shortsets.values())|set(g for pair in case_ids for g in pair)|{by_symbol['HSL1']}
    write('tables/gene_annotations.csv',[dict(gene_id=g,symbol=info[g]['symbol'],platform_symbol=info[g]['platform_symbol'],
        symbol_source=info[g]['symbol_source'],accessions=';'.join(sorted(info[g].get('accessions',set()))),
        Process=info[g]['Process'],Function=info[g]['Function'],
        GO_terms=';'.join(k+':'+v for k,v in sorted(info[g].get('GO',{}).items()))) for g in sorted(selected)])
    # Raw GEO boundary values: all rows, canonical ORFs, and clustering input are distinct denominators.
    canonical=np.array([bool(re.fullmatch(r'Y[A-P][LR]\d{3}[CW](?:-[A-Z])?',g)) for g in raw_ids])
    clusterraw=np.array([rawmap[g] for g in ids]);cap=clusterraw==2
    capcounts=[]
    for c in range(5):
        group=labels==c
        capcounts.append(dict(cluster=c,size=int(group.sum()),any_plus2=int(cap[group].any(axis=1).sum()),
             t10_plus2=int(cap[group,1].sum()),fraction_any=float(cap[group].any(axis=1).mean())))
    write('tables/plus2_by_cluster.csv',capcounts)
    write('tables/published_value_boundaries.csv',[dict(time=int(t),all_rows_plus2=int((rawX[:,j]==2).sum()),
        canonical_genes_plus2=int(((rawX[:,j]==2)&canonical).sum()),clustering_genes_plus2=int(cap[:,j].sum()),
        all_rows_minus2=int((rawX[:,j]==-2).sum())) for j,t in enumerate(times)])
    write('tables/plus2_gene_audit.csv',[dict(gene_id=g,symbol=symbols.get(g,g),cluster=int(labels[i]),
       any_plus2=bool(cap[i].any()),t10_plus2=bool(cap[i,1]),plus2_times=';'.join(str(t) for t,v in zip(times,cap[i]) if v)) for i,g in enumerate(ids)])
    # Check the submitted SOFT values/ratios and original GenePix spots without equating QC layers.
    family=gzip.open(ROOT.parent/'data/gse3635/raw/GSE3635_family.soft.gz','rt',encoding='utf-8').read()
    section=family.split('^SAMPLE = GSM81065')[1].split('^SAMPLE = ')[0]
    soft=list(csv.DictReader(io.StringIO(section.split('!sample_table_begin')[1].split('!sample_table_end')[0].strip()),delimiter='\t'))
    plus={r['ID_REF'].upper() for r in soft if number(r['VALUE'])==2}
    lines=gzip.open(ROOT.parent/'data/gse3635/raw/GSM81065.gpr.gz','rt',encoding='latin1').read().splitlines()
    start=next(i for i,s in enumerate(lines) if s.startswith('"Block"'))
    spots=list(csv.DictReader(io.StringIO('\n'.join(lines[start:])),delimiter='\t'))
    gpr=[]
    for i,r in enumerate(spots):
        g=r['ID'].upper()
        gpr.append(dict(spot_row=i+1,gene_id=g,published_plus2=g in plus,
            foreground_635=number(r['F635 Median']),background_635=number(r['B635 Median']),
            foreground_532=number(r['F532 Median']),background_532=number(r['B532 Median']),
            corrected_635=number(r['F635 Median - B635']),corrected_532=number(r['F532 Median - B532']),
            ratio_medians=number(r['Ratio of Medians']),raw_log_ratio=number(r['Log Ratio']),
            flag=number(r['Flags']),saturation_635=number(r['F635 % Sat.']),saturation_532=number(r['F532 % Sat.'])))
    write('tables/GSM81065_raw_spot_audit.csv',gpr)
    gpr_summary=[]
    for group in [True,False]:
        rr=[r for r in gpr if r['published_plus2']==group];n=len(rr)
        gpr_summary.append(dict(group='published_plus2' if group else 'other_spots',spots=n,
          denominator_nonpositive=sum(r['corrected_532']<=0 for r in rr),negative_flags=sum(r['flag']<0 for r in rr),
          ratio100000=sum(r['ratio_medians']==100000 for r in rr),raw_log_greater_2=sum(r['raw_log_ratio']>2 for r in rr),
          both_channels_zero_saturation=sum(r['saturation_635']==0 and r['saturation_532']==0 for r in rr)))
    write('tables/raw_QC_group_summary.csv',gpr_summary)
    soft_caps=[r for r in soft if number(r['VALUE'])==2]
    # Curated interactions: all top-3/medoid pairs plus the explicit user cases.
    target_pairs={frozenset(pair) for pair in case_ids}
    for group in shortsets.values():
        target_pairs|={frozenset([a,b]) for a in group for b in group if a!=b}
    for a,b in [('ELM1','HSL1'),('HSL1','HSL7')]:target_pairs.add(frozenset([by_symbol[a],by_symbol[b]]))
    biofile=next((ROOT/'sources').glob('BIOGRID-ORGANISM-Saccharomyces_cerevisiae*.txt'))
    interactions=[]
    with biofile.open(encoding='utf-8-sig',newline='') as f:
        reader=csv.DictReader(f,delimiter='\t');bio_fields=reader.fieldnames
        for r in reader:
            if frozenset([r['Systematic Name Interactor A'],r['Systematic Name Interactor B']]) in target_pairs:interactions.append(r)
    write('tables/BioGRID_selected_evidence.csv',interactions,bio_fields)
    for row,(a,b) in zip(cases,case_ids):
        evidence=[r for r in interactions if {r['Systematic Name Interactor A'],r['Systematic Name Interactor B']}=={a,b}]
        row['BioGRID_rows']=len(evidence)
        row['BioGRID_experiments']=';'.join(sorted({r['Experimental System'] for r in evidence}))
        row['BioGRID_sources']=';'.join(sorted({r['Publication Source'] for r in evidence}))
    write('tables/case_correlations.csv',cases)
    # Whole C1 pair-correlation sensitivity, not just one selected pair.
    C1=X[labels==1]
    pairs=np.triu_indices(len(C1),1)
    pair_r=np.corrcoef(C1)[pairs];pair_drop=np.corrcoef(C1[:,times!=10])[pairs]
    write('tables/C1_pairwise_correlation.csv',[dict(pair_index=i,r_full=float(a),r_no_t10=float(b)) for i,(a,b) in enumerate(zip(pair_r,pair_drop))])
    # Re-cluster every input gene after the pre-specified QC omission, retaining the old files.
    sys.path.insert(0,str(OLD));from accelerate_team import compile_modules
    sys.path.insert(0,str(ROOT.parent/'biological_validation_20261127'));from fast_cluster import fit
    from numba import set_num_threads
    original,f,matrix,C,_,_=compile_modules(OLD/'source_snapshot')
    set_num_threads(min(8,os.cpu_count() or 1))
    X12=X[:,times!=10];X12=X12-X12.mean(axis=1,keepdims=True);t12=times[times!=10].astype(float)
    out=ROOT/'sensitivity';out.mkdir(exist_ok=True);cache=out/'standard_no_t10.npz'
    if cache.exists():
        data=np.load(cache);newlabels=data['labels'];newmedoids=data['medoids']
    else:
        print('Recomputing all 6214 genes after t10 omission',flush=True)
        D12=matrix(X12,t12,C(*original.Config().__dict__.values()))
        # Validate modified-time-grid distances with the original implementation.
        for a,b in np.random.default_rng(29).integers(0,len(ids),size=(50,2)):
            assert np.isclose(D12[a,b],original.dtw_distance(X12[a].tolist(),X12[b].tolist(),t12.tolist(),original.Config()),atol=1e-12,rtol=1e-12)
        newlabels,newmedoids,objective=fit(D12,5,42)
        np.savez_compressed(cache,labels=newlabels,medoids=newmedoids,objective=objective)
        del D12
    write('sensitivity/assignments_no_t10.csv',[dict(gene_id=g,old_cluster=int(labels[i]),new_cluster=int(newlabels[i])) for i,g in enumerate(ids)])
    confusion=np.zeros((5,5),dtype=int)
    for old,new in zip(labels,newlabels):confusion[old,new]+=1
    row,col=linear_sum_assignment(-confusion)
    mapping={int(n):int(o) for o,n in zip(row,col)}
    aligned=np.array([mapping[int(c)] for c in newlabels])
    write('sensitivity/cluster_overlap.csv',[dict(old_cluster=i,new_cluster=j,count=int(confusion[i,j])) for i in range(5) for j in range(5)])
    summary=dict(genes=len(ids),raw_rows=len(raw_ids),raw_min=float(np.nanmin(rawX)),raw_max=float(np.nanmax(rawX)),
        full_raw_t10_plus2=int((rawX[:,1]==2).sum()),canonical_t10_plus2=int(((rawX[:,1]==2)&canonical).sum()),
        noncanonical_plus2=[g for g,v,c in zip(raw_ids,rawX[:,1]==2,canonical) if v and not c],
        C1=capcounts[1],soft_t10_plus2_all_ratio100=all(number(r['Ratio'])==100 for r in soft_caps),
        soft_t10_plus2_flagged=sum(r['Flagged?']=='TRUE' for r in soft_caps),
        C1_pair_r_median=float(np.nanmedian(pair_r)),C1_pair_r_no10_median=float(np.nanmedian(pair_drop)),
        reclustering_ARI=float(adjusted_rand_score(labels,newlabels)),
        matched_cluster_retention=float(np.mean(labels==aligned)),
        old_C1_retention_after_global_matching=float(np.mean(aligned[labels==1]==1)),
        old_C1_best_overlap_fraction=float(confusion[1].max()/sum(labels==1)),
        new_cluster_sizes=np.bincount(newlabels,minlength=5).tolist(),
        new_medoid_symbols=[symbols.get(ids[i],ids[i]) for i in newmedoids],
        label_alignment=mapping,BioGRID_version='5.0.263',BioGRID_selected_rows=len(interactions))
    dump(ROOT/'summary.json',summary)
    # Save data and display metadata so the visual report does not require re-downloading.
    np.savez_compressed(ROOT/'plot_data.npz',X=X,raw=np.array([rawmap[g] for g in ids]),times=times,
        labels=labels,newlabels=newlabels,confusion=confusion,X12=X12,t12=t12,newmedoids=newmedoids,
        C1_pair_r=pair_r,C1_pair_drop=pair_drop,external_times=external_times,
        external=np.array([external[g] for g in ids if g in external]))
    dump(ROOT/'plot_metadata.json',dict(ids=ids,external_ids=[g for g in ids if g in external],symbols=symbols,
        medoids=medoids,top3=[[r['gene_id'] for r in tops if r['cluster']==c] for c in range(5)],case_ids=case_ids))
    after=protected();assert before==after,'A protected source outside the new directory changed'
    dump(ROOT/'verification.json',dict(status='passed',external_files_unchanged=True,protected_files=len(before),
        top3_names_match_user=True,raw_vs_centered_relation_checked=True,modified_DTW_pairs_checked=50,
        distance_sha256=meta['distance_sha256'],assignment_sha256=meta['assignment_sha256'],
        source_inputs={str(p):sha(p) for p in [ROOT.parent/'data/gse3635/raw/GSE3635_series_matrix.txt.gz',
             ROOT/'sources/GSE4987_series_matrix.txt.gz',biofile]},summary=summary))
    print(json.dumps(summary,ensure_ascii=True,indent=2),flush=True)


if __name__=='__main__':main()
