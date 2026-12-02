"""Validate six-cluster GSE3635 partitions from four distance methods."""

import csv
import hashlib
import json
import random
import re
import time
from collections import defaultdict, namedtuple
from dataclasses import asdict
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np
from numba import njit, prange
from scipy.spatial.distance import pdist, squareform
from scipy.stats import fisher_exact, hypergeom

from algorithm import dtw, euclidean, pearson

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / 'data' / 'real' / 'Biological_validation'
EXPRESSION = ROOT / 'data' / 'real' / 'GSE3635' / 'centered.csv'
RESULTS = ROOT / 'output'

# The two-penalty mode had the highest mean ARI on the six-class tuning task.
DTW_MODES = {'standard': 'standard', 'diagonal-time': 'Diagonal & Time'}
METHODS = ['standard', 'euclidean', 'pearson', 'diagonal-time']
N_CLUSTERS = 6
SEEDS = list(range(42, 62))
DTWParameters = namedtuple('DTWParameters', ['step_penalty', 'time_penalty'])
compiled_dtw = njit(dtw.dtw_distance)


@njit(parallel=True)
def dtw_matrix(expression, times, params):
    n = len(expression)
    distances = np.zeros((n, n), dtype=np.float64)
    for i in prange(n):
        for j in range(i + 1, n):
            distances[i, j] = compiled_dtw(expression[i], expression[j], times, params)
    for i in prange(n):
        for j in range(i):
            distances[i, j] = distances[j, i]
    return distances


def file_hash(path):
    digest = hashlib.sha256()
    with path.open('rb') as file:
        for block in iter(lambda: file.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def save_array(path, save, *args, **kwargs):
    with NamedTemporaryFile(dir=path.parent, delete=False) as file:
        temporary = Path(file.name)
        try:
            save(file, *args, **kwargs)
        except BaseException:
            file.close()
            temporary.unlink()
            raise
    try:
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def prepare_distances(expression, times):
    input_hash = file_hash(EXPRESSION)
    matrices = {}
    for method in METHODS:
        mode = DTW_MODES.get(method)
        params = asdict(dtw.Config(**dtw.MODES[mode])) if mode else {}
        source = dtw if mode else {'euclidean': euclidean, 'pearson': pearson}[method]
        expected = dict(method=method, mode=mode, parameters=params, input_sha256=input_hash,
                        algorithm_sha256=file_hash(Path(source.__file__)))
        path = INPUT / 'distances' / method / 'distance_matrix.npy'
        metadata = path.with_name('run.json')
        if path.is_file() and metadata.is_file():
            previous = json.loads(metadata.read_text(encoding='utf-8'))
            if previous == dict(expected, distance_sha256=file_hash(path)):
                matrices[method] = previous
                continue

        print(f'{method}: computing GSE3635 distances', flush=True)
        if mode:
            distances = dtw_matrix(expression, times, DTWParameters(**params))
        elif method == 'euclidean':
            distances = squareform(pdist(expression, 'euclidean'))
        else:
            centered = expression - expression.mean(axis=1, keepdims=True)
            norms = np.linalg.norm(centered, axis=1)
            flat = norms / np.sqrt(len(times)) <= 1e-12 * np.maximum(1., np.abs(expression).max(axis=1))
            normalized = centered / np.where(flat, 1., norms)[:, None]
            distances = np.clip(1. - normalized @ normalized.T, 0., 2.)
            distances[flat, :] = 1.
            distances[:, flat] = 1.
            distances[np.ix_(flat, flat)] = 0.
            np.fill_diagonal(distances, 0.)

        if (not np.isfinite(distances).all() or np.any(distances < 0)
                or not np.array_equal(distances, distances.T) or np.any(distances.diagonal())):
            raise ValueError(f'{method}: expected finite, nonnegative, symmetric distances with a zero diagonal')
        scalar_distance = dtw.dtw_distance if mode else getattr(source, f'{method}_distance')
        values, sample_times = expression.tolist(), times.tolist()
        config = (dtw.Config(**params),) if mode else ()
        rng = random.Random(42)
        for _ in range(40):
            i, j = sorted(rng.sample(range(len(values)), 2))
            expected_value = scalar_distance(values[i], values[j], sample_times, *config)
            if not np.isclose(distances[i, j], expected_value, atol=1e-12, rtol=1e-12):
                raise ValueError(f'{method}: generated distance differs from the scalar algorithm at ({i}, {j})')
        path.parent.mkdir(parents=True, exist_ok=True)
        save_array(path, np.save, distances)
        matrices[method] = dict(expected, distance_sha256=file_hash(path))
        dump(metadata, matrices[method])
    return matrices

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
    for g in members: total+=D[candidate,g]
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

def fit(D,k=N_CLUSTERS,seed=42,n_init=5,max_iter=100):
    rng=random.Random(seed)
    starts=np.array([rng.sample(range(len(D)),k) for _ in range(n_init)],dtype=np.int64)
    return core(D,starts,max_iter)

@njit(cache=False)
def pair_score(labels,edges):
    numerator=0
    for pair in edges:
        if labels[pair[0]]==labels[pair[1]]:numerator+=1
    counts=np.bincount(labels)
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

def run_seeds(ids, cache_dir):
    for method in METHODS:
        matrix_path = INPUT / 'distances' / method / 'distance_matrix.npy'
        folder = cache_dir / 'seed_runs' / method
        folder.mkdir(parents=True, exist_ok=True)
        missing_seeds = [seed for seed in SEEDS if not (folder / f'seed_{seed}.npz').is_file()]
        distances = np.load(matrix_path, mmap_mode='r')
        if distances.shape != (len(ids), len(ids)):
            raise ValueError(f'{matrix_path}: distance matrix shape does not match the expression table')
        for seed in missing_seeds:
            start = time.perf_counter()
            labels, medoids, objective = fit(distances, seed=seed)
            save_array(folder / f'seed_{seed}.npz', np.savez_compressed, labels=labels,
                       medoids=medoids, objective=objective, seconds=time.perf_counter() - start)
        del distances
        print(f'{method}: {len(SEEDS) - len(missing_seeds)} cached, {len(missing_seeds)} computed', flush=True)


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
    refroot=INPUT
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
    write(RESULTS/'input/spellman_annotations.csv',ref)
    maprows=[dict(term=t,categories=';'.join(mapping[t]),unmapped_other=not bool(mapping[t])) for t in sorted(mapping)]
    target=RESULTS/'input/process_mapping.csv'
    write(target,maprows)
    gofile=INPUT/'GO_long.csv'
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
    dump(RESULTS/'annotation_summary.json',stats)
    return bases,universes,bp,termnames,aspects,ref,stats

def enrichment(ids,bases,universes,termnames,aspects,cache_dir):
    lookup={g:i for i,g in enumerate(ids)}
    rawfunctions={r['gene_id']:r['Function_raw'] for r in load_csv(RESULTS/'input/spellman_annotations.csv')}
    for basis,ann in bases.items():
        universe=set(universes[basis]);N=len(universe)
        terms=defaultdict(set)
        for g in universe:
            for t in ann[g]:terms[t].add(g)
        tested=sorted(t for t,genes in terms.items() if len(genes)>=5 and len(genes)<N)
        records=[]
        for method in METHODS:
            labels=np.load(cache_dir/'seed_runs'/method/'seed_42.npz')['labels']
            for cluster in range(N_CLUSTERS):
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
        write(RESULTS/'tables'/f'{basis}_all_tests.csv',records)
        write(RESULTS/'tables'/f'{basis}_significant.csv',[r for r in records if r['significant_enrichment']],list(records[0]))
        cluster_summary=[]
        for method in METHODS:
            for cluster in range(N_CLUSTERS):
                subset=[r for r in records if r['method']==method and r['cluster']==cluster]
                write(RESULTS/'tables/per_cluster'/basis/method/f'cluster_{cluster}.csv',subset)
                significant=sorted([r for r in subset if r['significant_enrichment']],key=lambda r:r['q_enrichment'])
                best=significant[0] if significant else None
                cluster_summary.append(dict(method=method,cluster=cluster,background_N=N,annotated_cluster_n=subset[0]['n'],
                    tested_labels=len(subset),significant_phi=sum(r['q_phi']<.05 for r in subset),
                    significant_enrichment=len(significant),top_term=best['term_name'] if best else '',
                    top_term_q=best['q_enrichment'] if best else '',top_hit_genes=best['hit_genes'] if best else ''))
        write(RESULTS/'tables'/f'{basis}_cluster_summary.csv',cluster_summary)
    # Known-cycle-gene enrichment has a different, full-expression background.
    refs=set(bases['Phase']);universe=set(ids);N=len(ids);K=len(refs&universe);membership=[]
    for method in METHODS:
        labels=np.load(cache_dir/'seed_runs'/method/'seed_42.npz')['labels']
        for c in range(N_CLUSTERS):
            group={g for i,g in enumerate(ids) if labels[i]==c};a=len(group&refs);n=len(group)
            membership.append(dict(method=method,cluster=c,N=N,K=K,n=n,a=a,fold=(a/n)/(K/N),p_value=float(hypergeom.sf(a-1,N,K,n))))
    for r,q in zip(membership,bh([r['p_value'] for r in membership])):r['q_global']=float(q)
    write(RESULTS/'tables/Spellman_membership.csv',membership)

def edges_for(genes,annotations):
    tags=sorted(set().union(*(annotations[g] for g in genes)))
    index={t:i for i,t in enumerate(tags)}
    B=np.zeros((len(genes),len(tags)),dtype=np.int32)
    for i,g in enumerate(genes):
        for t in annotations[g]:B[i,index[t]]=1
    A=B@B.T>0
    edges=np.column_stack(np.where(np.triu(A,1))).astype(np.int64)
    return edges

def similarity(ids,bases,universes,bp,cache_dir):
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
        for method in METHODS:
            for seed in SEEDS:
                labels=np.load(cache_dir/'seed_runs'/method/f'seed_{seed}.npz')['labels'][idx]
                score=float(pair_score(labels,edges))
                seedrows.append(dict(scenario=scenario,method=method,seed=seed,N=len(genes),S=score,
                    analytic_null_mean=baseline,ratio=score/baseline if baseline else None))
            labels=np.load(cache_dir/'seed_runs'/method/'seed_42.npz')['labels'][idx]
            actual=float(pair_score(labels,edges))
            cache=cache_dir/'permutations'/scenario/f'{method}.npy';cache.parent.mkdir(parents=True,exist_ok=True)
            if cache.exists():null=np.load(cache)
            else:
                null=null_scores(labels,edges,N_PERM,20261127);save_array(cache,np.save,null)
            p=(1+int(np.count_nonzero(null>=actual-1e-15)))/(N_PERM+1)
            results.append(dict(scenario=scenario,method=method,N=len(genes),S=actual,null_mean=float(null.mean()),
                analytic_null_mean=baseline,ratio=actual/baseline,permutation_p=p,
                permutation_z=(actual-null.mean())/null.std(ddof=1) if null.std()>0 else None,
                permutations=N_PERM,seed=42))
            for c in range(N_CLUSTERS):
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
    write(RESULTS/'tables/similarity_permutations.csv',results)
    write(RESULTS/'tables/similarity_seeds.csv',seedrows)
    write(RESULTS/'tables/similarity_seed_summary.csv',summary)
    write(RESULTS/'tables/similarity_clusters_descriptive.csv',per_cluster)
    dump(RESULTS/'input/common_background.json',dict(genes=common,N=len(common)))

def run():
    ids, times, expression = dtw.read_matrix(EXPRESSION)
    matrices = prepare_distances(np.asarray(expression), np.asarray(times))
    summary = dict(k=N_CLUSTERS, genes=len(ids), timepoints=times, seeds=SEEDS,
                   permutations=N_PERM, methods=matrices)
    annotations_hashes = {name: file_hash(INPUT / name)
                          for name in ('orf800.txt', 'CellCycle98.txt', 'GO_long.csv', 'manifest.json')}
    cache_inputs = dict(summary, annotations=annotations_hashes, validation_sha256=file_hash(Path(__file__)))
    cache_key = hashlib.sha256(json.dumps(cache_inputs, sort_keys=True).encode()).hexdigest()[:16]
    cache_dir = RESULTS / 'cache' / cache_key
    run_seeds(ids, cache_dir)
    bases, universes, bp, names, aspects, _, _ = annotations(ids)
    enrichment(ids, bases, universes, names, aspects, cache_dir)
    similarity(ids, bases, universes, bp, cache_dir)
    dump(RESULTS / 'run.json', dict(summary, cache=str(cache_dir.relative_to(RESULTS))))
    print(f'Biological validation tables: {RESULTS / "tables"}', flush=True)


if __name__ == '__main__':
    run()
