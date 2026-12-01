"""Generate biological-validation figures and numeric tables.

Run: python -B run_validation.py
Runs clustering, statistics and plotting; reuses saved caches.
Requires ./go_enrichment_20261124, ../go_annotation and ../data/references.
No narrative report is generated. Original scripts are retained.
"""
import csv
import json
import os
import random
import re
import sys
import time
from collections import defaultdict
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
UPSTREAM = HERE / 'go_enrichment_20261124'
os.environ.setdefault('MPLCONFIGDIR', str(HERE / '.mplconfig'))

import numpy as np
from numba import njit
from scipy.stats import fisher_exact, hypergeom

# diagonal-time had the highest mean ARI on the medium-difficulty simulation (k=6).
METHODS = ['standard', 'diagonal-time', 'euclidean', 'pearson']
SEEDS = list(range(42, 62))

# Computation

@njit(cache=False)
def assign(D,medoids):
    labels=np.full(len(D),-1,np.int64)
    for c,g in enumerate(medoids): labels[g]=c
    for g in range(len(D)):
        if labels[g]!=-1: continue
        closest=0
        for c in range(1,len(medoids)):
            if D[g,medoids[c]]<D[g,medoids[closest]]: closest=c
        labels[g]=closest
    return labels

@njit(cache=False)
def cost(D,candidate,members):
    total=0.
    for g in members: total+=D[g,candidate]
    return total

@njit(cache=False)
def core(D,starts,max_iter):
    best_cost=np.inf
    best_labels=np.empty(len(D),np.int64)
    best_medoids=starts[0].copy()
    for initial in starts:
        medoids=initial.copy()
        for iteration in range(max_iter):
            labels=assign(D,medoids)
            updated=medoids.copy()
            for c in range(len(medoids)):
                members=np.where(labels==c)[0]
                best_gene=medoids[c];lowest=cost(D,best_gene,members)
                for candidate in members:
                    if candidate==medoids[c]: continue
                    value=cost(D,candidate,members)
                    if value<lowest:
                        best_gene=candidate;lowest=value
                updated[c]=best_gene
            if np.array_equal(updated,medoids): break
            medoids=updated
        labels=assign(D,medoids)
        objective=0.
        for i,c in enumerate(labels): objective+=D[i,medoids[c]]
        if objective<best_cost:
            best_cost=objective;best_labels=labels.copy();best_medoids=medoids.copy()
    return best_labels,best_medoids,best_cost

def fit(D,k=5,seed=42,n_init=5,max_iter=100):
    rng=random.Random(seed)
    starts=np.array([rng.sample(range(len(D)),k) for _ in range(n_init)],dtype=np.int64)
    return core(D,starts,max_iter)

@njit(cache=False)
def pair_score(labels,edges):
    numerator=0
    for pair in edges:
        if labels[pair[0]]==labels[pair[1]]:numerator+=1
    counts=np.bincount(labels,minlength=5)
    denominator=0
    for n in counts:denominator+=n*(n-1)//2
    return numerator/denominator if denominator else np.nan

@njit(cache=False)
def null_scores(labels,edges,n_permutations,seed):
    np.random.seed(seed)
    scores=np.empty(n_permutations)
    for b in range(n_permutations):
        scores[b]=pair_score(np.random.permutation(labels),edges)
    return scores

# Initialization stability

def load_csv(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))

def run_seeds():
    for method in METHODS:
        D = np.load(UPSTREAM / 'clustering' / method / 'distance_matrix.npy')
        folder = HERE / 'seed_runs' / method
        folder.mkdir(parents=True, exist_ok=True)
        for seed in SEEDS:
            output = folder / f'seed_{seed}.npz'
            if output.exists():
                continue
            start = time.perf_counter()
            labels, medoids, objective = fit(D, 5, seed)
            np.savez_compressed(output, labels=labels, medoids=medoids,
                                objective=objective, seconds=time.perf_counter()-start)
        print(f'{method}: seeds ready', flush=True)

CATEGORIES=['DNA replication and repair','Chromatin and silencing','Mitosis and segregation',
 'Cell cycle regulation','Cytoskeleton','Cell wall and cytokinesis','Budding and polarity',
 'Mating and pheromone','Meiosis and sporulation','Transport','Secretion and trafficking',
 'Transcription and RNA processing','Protein processing and turnover','Metabolism']

N_PERM=10000

# Annotations, statistics and figures

def dump(p,obj):
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(obj,ensure_ascii=True,indent=2)+'\n',encoding='utf-8')

def write(p,rows,fields=None):
    p.parent.mkdir(parents=True,exist_ok=True)
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields or list(rows[0]));w.writeheader();w.writerows(rows)

def bh(p):
    p=np.asarray(p);order=np.argsort(p,kind='stable')
    v=np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]
    q=np.empty(len(p));q[order]=np.minimum(v,1.);return q

def clean(value):
    # Retain meaningful qualifiers, remove only '(putative)', preserve raw text.
    value=re.sub(r'\(putative\)','',value.lower()).replace('metbolism','metabolism').replace('acod','acid')
    return re.sub(r'\s+',' ',value).strip()

def categories(term):
    rules=[r'dna (replication|repair)|recombination',r'chromatin|silencing|telomere length',
      r'mitosis|chromosome (segregation|condensation|transmission)|sister chromatid',
      r'cell cycle|checkpoint',r'cytoskeleton',r'cell wall|cytokinesis',
      r'bud |polarity|polarized growth|pseudohyphal',r'mating|pheromone|karyogamy|nuclear fusion|homothallic',
      r'meiosis|sporulation|spore formation',r'transport|permease|uptake|export|import|protein targeting',
      r'secretion|membrane trafficking|golgi|endocytosis|vacuole biogenesis',
      r'transcription|rna processing|rna splicing|rna 3.*processing',
      r'protein (glycosylation|degradation|processing|folding|synthesis)',
      r'metabolism|biosynthesis|glycolysis|gluconeogenesis|respiration|oxidative phosphorylation|atp synthesis|tca cycle|diauxic shift|assimilation|one-carbon|ethanol utilization|sucrose utilization|glucose repression']
    result=[category for category,pattern in zip(CATEGORIES,rules) if re.search(pattern,term)]
    # Cell-wall biosynthesis is not classified as generic metabolic biosynthesis.
    if 'Cell wall and cytokinesis' in result and 'Metabolism' in result:result.remove('Metabolism')
    return result

def annotations(ids):
    refroot=HERE.parent/'data/references'
    known=set((refroot/'orf800.txt').read_text().split())
    raw=list(csv.reader((refroot/'CellCycle98.txt').read_text(encoding='latin1').splitlines(),delimiter='\t'))
    ref=[];fine={};coarse={};phase={};mapping={}
    for r in raw:
        if len(r)<9:continue
        gene=r[6].strip().upper();rule='ORF'
        if not gene and r[7].strip()==r[8].strip() and r[7].strip() in known:
            gene=r[7].strip();rule='blank ORF restored from agreeing YPD/SGD names and orf800'
        if gene not in known:continue
        terms={clean(t) for t in r[0].split(';')}-{'' ,'unknown'}
        groups=set()
        for term in terms:
            mapped=categories(term);groups.update(mapped);mapping[term]=mapped
        fine[gene]=terms;coarse[gene]=groups;phase[gene]={r[3].strip()} if r[3].strip() else set()
        ref.append(dict(gene_id=gene,Process_raw=r[0],Function_raw=r[1],phase=r[3],
             terms=';'.join(sorted(terms)),categories=';'.join(sorted(groups)),
             putative='putative' in r[0].lower(),mapping_rule=rule,in_expression=gene in ids,
             coarse_unmapped=bool(terms) and not groups))
    write(HERE/'input/spellman_annotations.csv',ref)
    maprows=[dict(term=t,categories=';'.join(mapping[t]),unmapped_other=not bool(mapping[t])) for t in sorted(mapping)]
    target=HERE/'input/process_mapping.csv'
    write(target,maprows)
    gofile=HERE.parent/'go_annotation/results/GO_long.csv'
    gm=json.loads((gofile.parent/'manifest.json').read_text(encoding='utf-8'))
    go=defaultdict(set);bp=defaultdict(set);termnames={};aspects={}
    for r in load_csv(gofile):
        if r['GO_code'] in ['GO:0008150','GO:0003674','GO:0005575']:continue
        go[r['gene_id']].add(r['GO_code']);termnames[r['GO_code']]=r['GO_meaning'];aspects[r['GO_code']]=r['GO_aspect']
        if r['GO_aspect']=='biological_process':bp[r['gene_id']].add(r['GO_code'])
    bases={'Process_coarse':coarse,'Process_fine':fine,'Phase':phase,'GO_all':go}
    universes={name:sorted(g for g,tags in values.items() if tags and g in ids) for name,values in bases.items()}
    stats=dict(original_genes=800,process_known=sum(bool(v) for v in fine.values()),
        process_unknown=sum(r['Process_raw'].strip().lower()=='unknown' for r in ref),
        process_blank=sum(not r['Process_raw'].strip() for r in ref),
        fine_terms=len(mapping),coarse_categories=len(CATEGORIES),
        expression_genes=len(ids),spellman_in_expression=len(set(ids)&known),
        universes={k:len(v) for k,v in universes.items()},GO_release=gm['uniprot_release'],
        restored_ORFs=[r['gene_id'] for r in ref if r['mapping_rule']!='ORF'],
        unmapped_coarse_terms=[r['term'] for r in maprows if r['unmapped_other']],
        )
    dump(HERE/'annotation_summary.json',stats)
    return bases,universes,bp,termnames,aspects,ref,stats

def enrichment(ids,bases,universes,termnames,aspects):
    lookup={g:i for i,g in enumerate(ids)};tables={};allrows=[]
    rawfunctions={r['gene_id']:r['Function_raw'] for r in load_csv(HERE/'input/spellman_annotations.csv')}
    for basis,ann in bases.items():
        universe=set(universes[basis]);N=len(universe)
        terms=defaultdict(set)
        for g in universe:
            for t in ann[g]:terms[t].add(g)
        tested=sorted(t for t,genes in terms.items() if len(genes)>=5 and len(genes)<N)
        records=[]
        for method in METHODS:
            labels=np.load(HERE/'seed_runs'/method/'seed_42.npz')['labels']
            for cluster in range(5):
                group={g for g in universe if labels[lookup[g]]==cluster};n=len(group)
                for t in tested:
                    hits=sorted(group&terms[t]);a=len(hits);K=len(terms[t]);b=n-a;c=K-a;d=N-n-K+a
                    denominator=np.sqrt(float(n*(N-n)*K*(N-K)))
                    phi=(a*d-b*c)/denominator if denominator else None
                    two=fisher_exact([[a,b],[c,d]],alternative='two-sided').pvalue
                    greater=hypergeom.sf(a-1,N,K,n)
                    records.append(dict(basis=basis,method=method,cluster=cluster,term=t,
                        term_name=termnames.get(t,t),GO_aspect=aspects.get(t,''),N=N,K=K,n=n,a=a,b=b,c=c,d=d,
                        phi=phi,fold=(a/n)/(K/N) if n else None,p_phi=float(two),p_enrichment=float(greater),
                        hit_genes=';'.join(hits),Functions=';'.join(g+':'+rawfunctions.get(g,'') for g in hits)))
        for r,q1,q2 in zip(records,bh([r['p_phi'] for r in records]),bh([r['p_enrichment'] for r in records])):
            r.update(q_phi=float(q1),q_enrichment=float(q2),significant_enrichment=bool(q2<.05 and r['a']>=3 and r['fold'] is not None and r['fold']>1))
        write(HERE/'tables'/f'{basis}_all_tests.csv',records)
        write(HERE/'tables'/f'{basis}_significant.csv',[r for r in records if r['significant_enrichment']],list(records[0]))
        cluster_summary=[]
        for method in METHODS:
            for cluster in range(5):
                subset=[r for r in records if r['method']==method and r['cluster']==cluster]
                write(HERE/'tables/per_cluster'/basis/method/f'cluster_{cluster}.csv',subset)
                significant=sorted([r for r in subset if r['significant_enrichment']],key=lambda r:r['q_enrichment'])
                best=significant[0] if significant else None
                cluster_summary.append(dict(method=method,cluster=cluster,background_N=N,annotated_cluster_n=subset[0]['n'],
                    tested_labels=len(subset),significant_phi=sum(r['q_phi']<.05 for r in subset),
                    significant_enrichment=len(significant),top_term=best['term_name'] if best else '',
                    top_term_q=best['q_enrichment'] if best else '',top_hit_genes=best['hit_genes'] if best else ''))
        write(HERE/'tables'/f'{basis}_cluster_summary.csv',cluster_summary)
        tables[basis]=records;allrows+=records
    # Known-cycle-gene enrichment has a different, full-expression background.
    refs=set(bases['Phase']);universe=set(ids);N=len(ids);K=len(refs&universe);membership=[]
    for method in METHODS:
        labels=np.load(HERE/'seed_runs'/method/'seed_42.npz')['labels']
        for c in range(5):
            group={g for i,g in enumerate(ids) if labels[i]==c};a=len(group&refs);n=len(group)
            membership.append(dict(method=method,cluster=c,N=N,K=K,n=n,a=a,fold=(a/n)/(K/N),p_value=float(hypergeom.sf(a-1,N,K,n))))
    for r,q in zip(membership,bh([r['p_value'] for r in membership])):r['q_global']=float(q)
    write(HERE/'tables/Spellman_membership.csv',membership)
    return tables,membership

def edges_for(genes,annotations):
    tags=sorted(set().union(*(annotations[g] for g in genes)))
    index={t:i for i,t in enumerate(tags)}
    B=np.zeros((len(genes),len(tags)),dtype=np.int32)
    for i,g in enumerate(genes):
        for t in annotations[g]:B[i,index[t]]=1
    A=B@B.T>0
    edges=np.column_stack(np.where(np.triu(A,1))).astype(np.int64)
    return edges

def similarity(ids,bases,universes,bp):
    lookup={g:i for i,g in enumerate(ids)}
    scenarios={name:(universes[name],bases[name]) for name in ['Process_coarse','Process_fine','Phase']}
    scenarios['GO_BP']=(sorted(g for g,v in bp.items() if v and g in lookup),bp)
    common=sorted(set(universes['Process_coarse'])&{g for g,v in bp.items() if v}&set(ids))
    scenarios['common_Process_coarse']=(common,bases['Process_coarse'])
    scenarios['common_GO_BP']=(common,bp)
    results=[];seedrows=[];per_cluster=[]
    for scenario,(genes,ann) in scenarios.items():
        idx=np.array([lookup[g] for g in genes]);edges=edges_for(genes,ann)
        baseline=len(edges)/(len(genes)*(len(genes)-1)/2)
        for mi,method in enumerate(METHODS):
            for seed in SEEDS:
                labels=np.load(HERE/'seed_runs'/method/f'seed_{seed}.npz')['labels'][idx]
                score=float(pair_score(labels,edges))
                seedrows.append(dict(scenario=scenario,method=method,seed=seed,N=len(genes),S=score,
                    analytic_null_mean=baseline,ratio=score/baseline if baseline else None))
            labels=np.load(HERE/'seed_runs'/method/'seed_42.npz')['labels'][idx]
            actual=float(pair_score(labels,edges))
            cache=HERE/'permutations'/scenario/f'{method}.npy';cache.parent.mkdir(parents=True,exist_ok=True)
            if cache.exists():null=np.load(cache)
            else:
                null=null_scores(labels,edges,N_PERM,20261127);np.save(cache,null)
            p=(1+int(np.count_nonzero(null>=actual-1e-15)))/(N_PERM+1)
            results.append(dict(scenario=scenario,method=method,N=len(genes),S=actual,null_mean=float(null.mean()),
                analytic_null_mean=baseline,ratio=actual/baseline,permutation_p=p,
                permutation_z=(actual-null.mean())/null.std(ddof=1) if null.std()>0 else None,
                permutations=N_PERM,seed=42))
            for c in range(5):
                group=np.flatnonzero(labels==c)
                hits=sum(labels[i]==c and labels[j]==c for i,j in edges)
                per_cluster.append(dict(scenario=scenario,method=method,cluster=c,n=len(group),
                    shared_pairs=int(hits),all_pairs=len(group)*(len(group)-1)//2,
                    S=hits/(len(group)*(len(group)-1)/2) if len(group)>1 else None))
    # Adjust all scenario x method tests; 20 seeds are stability replicates, not 20 independent experiments.
    for r,q in zip(results,bh([r['permutation_p'] for r in results])):r['permutation_q']=float(q)
    summary=[]
    for scenario in scenarios:
        for method in METHODS:
            values=[r['ratio'] for r in seedrows if r['scenario']==scenario and r['method']==method]
            summary.append(dict(scenario=scenario,method=method,n_seeds=len(values),ratio_mean=float(np.mean(values)),
                ratio_sd=float(np.std(values,ddof=1)),ratio_min=min(values),ratio_max=max(values)))
    write(HERE/'tables/similarity_permutations.csv',results)
    write(HERE/'tables/similarity_seeds.csv',seedrows)
    write(HERE/'tables/similarity_seed_summary.csv',summary)
    write(HERE/'tables/similarity_clusters_descriptive.csv',per_cluster)
    dump(HERE/'input/common_background.json',dict(genes=common,N=len(common)))
    return results,summary

def figures(tables,similarity_summary):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from textwrap import fill
    folder=HERE/'figures';folder.mkdir(exist_ok=True)
    for basis in ['Process_coarse','Phase']:
        records=tables[basis];terms=sorted({r['term'] for r in records})
        fig,axes=plt.subplots(len(METHODS),1,figsize=(max(11,len(terms)*.8),9),sharex=True,layout='constrained')
        for ax,method in zip(axes,METHODS):
            for r in records:
                if r['method']!=method or r['phi'] is None:continue
                x=terms.index(r['term']);y=r['cluster']
                sc=ax.scatter(x,y,s=abs(r['phi'])*1250,c=[r['phi']],cmap='RdBu_r',vmin=-1,vmax=1,edgecolors='#777777',linewidth=.35)
                if r['q_phi']<.05:ax.text(x,y,'*',ha='center',va='center',fontsize=10,color='black')
            ax.set(yticks=range(5),ylabel='Cluster',title=method,xlim=(-.6,len(terms)-.4),ylim=(4.6,-.6))
            ax.grid(alpha=.15);ax.set_axisbelow(True)
        axes[-1].set_xticks(range(len(terms)),[fill(t,22) for t in terms],rotation=45,ha='right',fontsize=8)
        fig.suptitle(f'{basis}: binary cluster membership vs annotation (phi)\nArea = |phi|; red positive / blue negative; * two-sided Fisher BH q < 0.05',fontsize=13)
        fig.colorbar(sc,ax=axes,label='Phi coefficient',shrink=.55,pad=.02)
        for v in [.1,.3,.5]:axes[0].scatter([],[],s=v*1250,c='none',edgecolors='gray',label=f'|phi|={v}')
        axes[0].legend(loc='upper left',bbox_to_anchor=(1.08,1),fontsize=8)
        fig.savefig(folder/f'{basis}_phi_balloon.png',dpi=180);fig.savefig(folder/f'{basis}_phi_balloon.svg');plt.close(fig)
        for method in METHODS:
            fig,ax=plt.subplots(figsize=(13,5.4))
            for r in records:
                if r['method']!=method or r['phi'] is None:continue
                x=terms.index(r['term']);y=r['cluster']
                sc=ax.scatter(x,y,s=abs(r['phi'])*1450,c=[r['phi']],cmap='RdBu_r',vmin=-1,vmax=1,edgecolors='gray',linewidth=.4)
                if r['q_phi']<.05:ax.text(x,y,'*',ha='center',va='center',fontsize=12)
            ax.set(yticks=range(5),ylabel='Expression cluster',xlim=(-1.0,len(terms)-.3),ylim=(4.6,-.6))
            ax.set_xticks(range(len(terms)),[fill(t,17) for t in terms],rotation=40,ha='right',fontsize=8)
            ax.grid(alpha=.15);ax.set_axisbelow(True)
            fig.suptitle(f'{method}: {basis} association\nArea = |phi|; red positive, blue negative; * two-sided BH q<0.05',fontsize=12)
            fig.subplots_adjust(left=.08,right=.89,bottom=.43,top=.83)
            fig.colorbar(sc,ax=ax,label='Phi coefficient',fraction=.035,pad=.025)
            fig.savefig(folder/f'{basis}_phi_{method}.png',dpi=180);fig.savefig(folder/f'{basis}_phi_{method}.svg');plt.close(fig)
    # All five clusters remain visible, including those with no significant GO.
    go=tables['GO_all']
    for method in METHODS:
        selected=[]
        for c in range(5):
            hit=sorted([r for r in go if r['method']==method and r['cluster']==c and r['significant_enrichment'] and r['GO_aspect']=='biological_process'],key=lambda r:(r['q_enrichment'],r['p_enrichment']))
            for r in hit[:3]:
                if r['term'] not in selected:selected.append(r['term'])
        fig,ax=plt.subplots(figsize=(11,max(3.2,len(selected)*.5)),layout='constrained')
        if not selected:
            ax.text(.5,.5,'No significant biological-process terms',ha='center',transform=ax.transAxes)
        for r in go:
            if r['method']!=method or r['term'] not in selected:continue
            sc=ax.scatter(r['cluster'],selected.index(r['term']),s=r['a']*20,
                c=[-np.log10(max(r['q_enrichment'],1e-300))],cmap='viridis',vmin=0,vmax=max(1,max(-np.log10(max(x['q_enrichment'],1e-300)) for x in go)),
                edgecolor='black' if r['significant_enrichment'] else '#bbbbbb',linewidth=.8)
        ax.set_xticks(range(5),[f'C{c}' for c in range(5)])
        ax.set(xlim=(-.6,4.6),xlabel='Expression cluster',title=f'{method}: GO biological-process enrichment\nArea = gene hits; black outline = BH q<0.05 and hits>=3')
        names={r['term']:r['term_name'] for r in go}
        ax.set_yticks(range(len(selected)),[fill(names[t]+' '+t,65) for t in selected],fontsize=8);ax.invert_yaxis()
        ax.set_ylim(len(selected)-.65,-.65)
        if selected:fig.colorbar(sc,ax=ax,label='-log10(enrichment BH q)')
        for n in [3,10,20]:ax.scatter([],[],s=n*20,c='none',edgecolor='gray',label=f'{n} hits')
        ax.legend(fontsize=8,loc='upper left',bbox_to_anchor=(1.03,1))
        fig.savefig(folder/f'GO_BP_{method}.png',dpi=180);fig.savefig(folder/f'GO_BP_{method}.svg');plt.close(fig)
    scenarios=['Process_coarse','GO_BP','common_Process_coarse','common_GO_BP']
    fig,axes=plt.subplots(2,2,figsize=(14,9),layout='constrained')
    positions=range(len(METHODS))
    for ax,scenario in zip(axes.flat,scenarios):
        data=[next(r for r in similarity_summary if r['scenario']==scenario and r['method']==m) for m in METHODS]
        ax.bar(positions,[r['ratio_mean'] for r in data],yerr=[r['ratio_sd'] for r in data],capsize=3,color='#4477aa')
        ax.axhline(1,color='black',linestyle='--',lw=1)
        ax.set_xticks(positions,METHODS,rotation=45,ha='right',fontsize=8)
        ax.set(title=scenario,ylabel='S / expected random S')
    fig.suptitle('Within-cluster shared annotation: 20 initialization seeds\nError bars = sample SD across algorithm seeds, not biological uncertainty')
    fig.savefig(folder/'seed_stability.png',dpi=180);fig.savefig(folder/'seed_stability.svg');plt.close(fig)

def analyze_results():
    ids = [r['gene_id'] for r in load_csv(UPSTREAM / 'expression_input.csv')]
    bases, universes, bp, names, aspects, _, _ = annotations(ids)
    tables, _ = enrichment(ids, bases, universes, names, aspects)
    _, summary = similarity(ids, bases, universes, bp)
    figures(tables, summary)
    print(f'Figures and tables: {HERE}', flush=True)

def main():
    run_seeds()
    analyze_results()

if __name__ == '__main__':
    main()
