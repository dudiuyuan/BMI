"""Validate six-cluster GSE3635 partitions from four distance methods.

Writes five tables to biological_validation/results/ (see the README there):
summary.csv, pair_sharing.csv, enrichment.csv, clusters.csv and annotations.csv.
Distance matrices, k-medoids runs and permutations are cached in results/cache/.
"""

import csv
import re
import time
from collections import defaultdict, namedtuple
from hashlib import sha256
from pathlib import Path

import numpy as np
from numba import njit, prange
from scipy.spatial.distance import pdist, squareform
from scipy.stats import fisher_exact, hypergeom

from algorithm import dtw
from algorithm.k_medoids import k_medoids
from data.preprocessing import preprocess_expression

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / 'data' / 'real' / 'Biological_validation'
SPELLMAN_LABELS = INPUT / 'Spellman_gene_labels.csv'
EXPRESSION = ROOT / 'data' / 'real' / 'GSE3635' / 'expression.csv'
RESULTS = ROOT / 'biological_validation' / 'results'
CACHE = RESULTS / 'cache'

# best DTW uses the parameters with the highest mean ARI in six-class tuning.
DTW_MODES = {'standard': 'standard', 'best-dtw': 'Time'}
METHODS = ['standard', 'euclidean', 'pearson', 'best-dtw']
N_CLUSTERS = 6
SEEDS = list(range(42, 62))
GO_RELEASE = '2026_04'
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


def dtw_parameters(method):
    mode = DTW_MODES.get(method)
    return vars(dtw.Config(**dtw.MODES[mode])) if mode else {}


def get_distances(method, expression, times):
    # Load the cached matrix, or compute and cache it.
    path = CACHE / 'distances' / method / 'distance_matrix.npy'
    if path.is_file():
        return np.load(path)

    print(f'{method}: computing GSE3635 distances', flush=True)
    params = dtw_parameters(method)
    if method in DTW_MODES:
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

    path.parent.mkdir(parents=True, exist_ok=True)
    np.save(path, distances)
    return distances

# Computation

def pair_counts(labels, edges):
    # Number of within-cluster pairs that share an annotation, and of all within-cluster pairs.
    left, right = edges.T
    shared_pairs = np.count_nonzero(labels[left] == labels[right])
    sizes = np.bincount(labels)
    within_cluster_pairs = np.sum(sizes * (sizes - 1) // 2)
    return int(shared_pairs), int(within_cluster_pairs)


def pair_score(labels, edges):
    shared_pairs, within_cluster_pairs = pair_counts(labels, edges)
    return shared_pairs / within_cluster_pairs if within_cluster_pairs else np.nan


def null_scores(labels, edges, n_permutations, seed):
    rng = np.random.RandomState(seed)
    return np.array([pair_score(rng.permutation(labels), edges) for _ in range(n_permutations)])


# Initialization stability

def load_csv(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))


def seed_folder(method):
    return CACHE / 'seed_runs' / f'k{N_CLUSTERS}' / method


def load_labels(method, seed):
    return np.load(seed_folder(method) / f'seed_{seed}.npz')['labels']


def run_seeds(expression, times):
    for method in METHODS:
        folder = seed_folder(method)
        folder.mkdir(parents=True, exist_ok=True)
        missing_seeds = [seed for seed in SEEDS if not (folder / f'seed_{seed}.npz').is_file()]
        if missing_seeds:
            distances = get_distances(method, expression, times)
            distance_list = distances.tolist()    # the project k-medoids works on nested lists
            for seed in missing_seeds:
                start = time.perf_counter()
                labels, medoids = k_medoids(distance_list, k=N_CLUSTERS, seed=seed, n_init=5, max_iter=100)
                seconds = time.perf_counter() - start
                labels, medoids = np.array(labels), np.array(medoids)
                objective = distances[np.arange(len(labels)), medoids[labels]].sum()
                np.savez_compressed(folder / f'seed_{seed}.npz', labels=labels, medoids=medoids,
                                    objective=objective, seconds=seconds)
            del distances, distance_list
        print(f'{method}: {len(SEEDS) - len(missing_seeds)} cached, {len(missing_seeds)} computed', flush=True)


CATEGORIES=['DNA replication and repair','Chromatin and silencing','Mitosis and segregation',
 'Cell cycle regulation','Cytoskeleton','Cell wall and cytokinesis','Budding and polarity',
 'Mating and pheromone','Meiosis and sporulation','Transport','Secretion and trafficking',
 'Transcription and RNA processing','Protein processing and turnover','Metabolism']

N_PERM=10000

# Annotations, statistics and figures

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
    raw = load_csv(SPELLMAN_LABELS)
    known = {row['ORF'].strip().upper() for row in raw}
    if not known or '' in known or len(known) != len(raw):
        raise ValueError(f'{SPELLMAN_LABELS.name} must contain unique, nonempty ORFs')
    ref=[];fine={};coarse={};phase={};mapping={}
    for row in raw:
        gene = row['ORF'].strip().upper()
        process = row['Process']
        peak = row['Peak'].strip()
        terms = {clean(term) for term in process.split(';')} - {'', 'unknown'}
        groups=set()
        for term in terms:
            mapped=categories(term);groups.update(mapped);mapping[term]=mapped
        fine[gene]=terms;coarse[gene]=groups;phase[gene]={peak} if peak else set()
        ref.append(dict(gene_id=gene,Process_raw=process,Function_raw=row['Function'],phase=peak,
             terms=';'.join(sorted(terms)),categories=';'.join(sorted(groups)),
             putative='putative' in process.lower(),mapping_rule='CSV ORF',in_expression=gene in ids,
             coarse_unmapped=bool(terms) and not groups))
    gofile=INPUT/'GO_long.csv'
    go=defaultdict(set);bp=defaultdict(set);termnames={};aspects={}
    for r in load_csv(gofile):
        if r['GO_code'] in ['GO:0008150','GO:0003674','GO:0005575']:continue
        go[r['gene_id']].add(r['GO_code']);termnames[r['GO_code']]=r['GO_meaning'];aspects[r['GO_code']]=r['GO_aspect']
        if r['GO_aspect']=='biological_process':bp[r['gene_id']].add(r['GO_code'])
    bases={'Process_coarse':coarse,'Process_fine':fine,'Phase':phase,'GO_all':go}
    universes={name:sorted(g for g,tags in values.items() if tags and g in ids) for name,values in bases.items()}

    # One long table with every annotation used above, one row per gene and label.
    in_expression = set(ids)
    rows = []
    for r in ref:
        gene = r['gene_id']
        common = dict(gene_id=gene, putative=r['putative'], in_expression=gene in in_expression)
        if r['phase']:
            rows.append(dict(common, source='Spellman_phase', term=r['phase'], term_name=r['phase'],
                             category='', GO_aspect=''))
        for term in sorted(fine[gene]):
            rows.append(dict(common, source='Spellman_process', term=term, term_name=term,
                             category=';'.join(mapping[term]), GO_aspect=''))
    for gene in sorted(go):
        for term in sorted(go[gene]):
            rows.append(dict(gene_id=gene, putative='', in_expression=gene in in_expression, source='GO',
                             term=term, term_name=termnames[term], category='', GO_aspect=aspects[term]))
    fields = ['gene_id', 'source', 'term', 'term_name', 'category', 'GO_aspect', 'putative', 'in_expression']
    write(RESULTS / 'annotations.csv', rows, fields)
    functions = {r['gene_id']: r['Function_raw'] for r in ref}
    return bases,universes,bp,termnames,aspects,functions

def test_term(group, term_genes, N, functions):
    # 2x2 table of cluster membership vs one annotation label within a background of N genes.
    hits = sorted(group & term_genes)
    n = len(group)
    K = len(term_genes)
    a = len(hits)
    b = n - a
    c = K - a
    d = N - n - K + a
    denominator = np.sqrt(float(n * (N - n) * K * (N - K)))
    return dict(N=N, K=K, n=n, a=a, b=b, c=c, d=d,
                phi=(a * d - b * c) / denominator if denominator else None,
                fold=(a / n) / (K / N) if n else None,
                p_phi=float(fisher_exact([[a, b], [c, d]], alternative='two-sided').pvalue),
                p_enrichment=float(hypergeom.sf(a - 1, N, K, n)),
                hit_genes=';'.join(hits),
                Functions=';'.join(g + ':' + functions.get(g, '') for g in hits))


def add_q_values(records):
    # BH correction within one annotation, over all methods, clusters and labels.
    q_phi = bh([r['p_phi'] for r in records])
    q_enrichment = bh([r['p_enrichment'] for r in records])
    for r, q1, q2 in zip(records, q_phi, q_enrichment):
        r['q_phi'] = float(q1)
        r['q_enrichment'] = float(q2)
        r['significant_enrichment'] = bool(q2 < .05 and r['a'] >= 3 and r['fold'] is not None and r['fold'] > 1)


def enrichment(ids, bases, universes, termnames, aspects, functions):
    """Test every cluster of seed 42 against every annotation label; return one list of rows."""
    lookup = {g: i for i, g in enumerate(ids)}
    labels = {method: load_labels(method, 42) for method in METHODS}
    all_records = []
    for basis, ann in bases.items():
        universe = set(universes[basis])
        N = len(universe)
        terms = defaultdict(set)
        for g in universe:
            for t in ann[g]:
                terms[t].add(g)
        tested = sorted(t for t, genes in terms.items() if len(genes) >= 5 and len(genes) < N)
        records = []
        for method in METHODS:
            for cluster in range(N_CLUSTERS):
                group = {g for g in universe if labels[method][lookup[g]] == cluster}
                for t in tested:
                    row = dict(annotation=basis, method=method, cluster=cluster, term=t,
                               term_name=termnames.get(t, t), GO_aspect=aspects.get(t, ''))
                    row.update(test_term(group, terms[t], N, functions))
                    records.append(row)
        add_q_values(records)
        all_records.extend(records)

    # Known cell-cycle genes against the background of all expressed genes.
    cycle_genes = set(bases['Phase']) & set(ids)
    records = []
    for method in METHODS:
        for cluster in range(N_CLUSTERS):
            group = {g for i, g in enumerate(ids) if labels[method][i] == cluster}
            row = dict(annotation='Spellman_cycle_genome', method=method, cluster=cluster,
                       term='cycle_gene', term_name='Spellman cell-cycle gene', GO_aspect='')
            row.update(test_term(group, cycle_genes, len(ids), functions))
            records.append(row)
    add_q_values(records)
    all_records.extend(records)
    return all_records

def edges_for(genes,annotations):
    tags=sorted(set().union(*(annotations[g] for g in genes)))
    index={t:i for i,t in enumerate(tags)}
    B=np.zeros((len(genes),len(tags)),dtype=np.int32)
    for i,g in enumerate(genes):
        for t in annotations[g]:B[i,index[t]]=1
    A=B@B.T>0
    edges=np.column_stack(np.where(np.triu(A,1))).astype(np.int64)
    return edges

def sharing_row(scenario, method, seed, cluster, n_genes, shared, pairs, baseline):
    share = shared / pairs if pairs else None
    return dict(annotation=scenario, method=method, seed=seed, cluster=cluster, n_genes=n_genes,
                n_pairs=pairs, shared_pairs=shared, share=share, expected_share=baseline,
                ratio=share / baseline if share is not None and baseline else None)


def similarity(ids, bases, universes, bp):
    """Share of within-cluster gene pairs with a common annotation; return (pair rows, summary rows)."""
    lookup={g:i for i,g in enumerate(ids)}
    scenarios={name:(universes[name],bases[name]) for name in ['Process_coarse','Process_fine','Phase']}
    scenarios['GO_BP']=(sorted(g for g,v in bp.items() if v and g in lookup),bp)
    # The common_ scenarios compare Process_coarse and GO_BP on the same genes.
    common=sorted(set(universes['Process_coarse'])&{g for g,v in bp.items() if v}&set(ids))
    scenarios['common_Process_coarse']=(common,bases['Process_coarse'])
    scenarios['common_GO_BP']=(common,bp)
    pair_rows = []
    summary = []
    for scenario,(genes,ann) in scenarios.items():
        idx=np.array([lookup[g] for g in genes]);edges=edges_for(genes,ann)
        baseline=len(edges)/(len(genes)*(len(genes)-1)/2)
        for method in METHODS:
            ratios = []
            for seed in SEEDS:
                labels = load_labels(method, seed)[idx]
                shared, pairs = pair_counts(labels, edges)
                row = sharing_row(scenario, method, seed, 'all', len(genes), shared, pairs, baseline)
                pair_rows.append(row)
                ratios.append(row['ratio'])

            labels = load_labels(method, 42)[idx]
            actual=float(pair_score(labels,edges))
            # Reuse permutations only for the same annotation pairs and cluster labels.
            fingerprint = sha256(edges.tobytes())
            fingerprint.update(labels.tobytes())
            cache_key = fingerprint.hexdigest()[:32]
            cache = CACHE / 'permutations' / scenario / f'{method}-{N_PERM}-{cache_key}.npy'
            if cache.exists():
                null = np.load(cache)
            else:
                null = null_scores(labels, edges, N_PERM, 20261127)
                cache.parent.mkdir(parents=True, exist_ok=True)
                np.save(cache, null)
            p=(1+int(np.count_nonzero(null>=actual-1e-15)))/(N_PERM+1)

            # Seed 42, cluster by cluster.
            for c in range(N_CLUSTERS):
                group=np.flatnonzero(labels==c)
                hits=sum(labels[i]==c and labels[j]==c for i,j in edges)
                pairs = len(group) * (len(group) - 1) // 2
                pair_rows.append(sharing_row(scenario, method, 42, c, len(group), int(hits), pairs, baseline))

            params = dtw_parameters(method)
            summary.append(dict(annotation=scenario, method=method, n_genes=len(genes),
                                n_seeds=len(ratios), ratio_mean=float(np.mean(ratios)),
                                ratio_sd=float(np.std(ratios, ddof=1)), ratio_min=min(ratios),
                                ratio_max=max(ratios), seed42_share=actual, expected_share=baseline,
                                seed42_ratio=actual / baseline, permutation_null_mean=float(null.mean()),
                                permutation_p=p,
                                permutation_z=(actual-null.mean())/null.std(ddof=1) if null.std()>0 else None,
                                k=N_CLUSTERS, permutations=N_PERM, GO_release=GO_RELEASE,
                                step_penalty=params.get('step_penalty', ''),
                                time_penalty=params.get('time_penalty', '')))
    # Adjust all scenario x method tests; 20 seeds are stability replicates, not 20 independent experiments.
    for r,q in zip(summary,bh([r['permutation_p'] for r in summary])):r['permutation_q']=float(q)
    return pair_rows, summary


def cluster_rows(ids, phases):
    """Seed-42 cluster label and medoid flag of every gene for every method."""
    rows = [dict(gene_id=gene, spellman_phase=phases.get(gene, '')) for gene in ids]
    for method in METHODS:
        saved = np.load(seed_folder(method) / 'seed_42.npz')
        medoids = set(saved['medoids'].tolist())
        for i, row in enumerate(rows):
            row[f'{method}_cluster'] = int(saved['labels'][i])
            row[f'{method}_is_medoid'] = int(i in medoids)
    return rows


def run():
    _, times, centered, _ = preprocess_expression(EXPRESSION)
    ids = [row[0] for row in centered]
    expression = np.array([row[1:] for row in centered], dtype=np.float64)
    times = np.array(times, dtype=np.float64)

    run_seeds(expression, times)
    bases, universes, bp, names, aspects, functions = annotations(ids)
    enrich = enrichment(ids, bases, universes, names, aspects, functions)
    pair_rows, summary = similarity(ids, bases, universes, bp)
    phases = {gene: next(iter(tags)) for gene, tags in bases['Phase'].items() if tags}

    write(RESULTS / 'summary.csv', summary)
    write(RESULTS / 'pair_sharing.csv', pair_rows)
    write(RESULTS / 'enrichment.csv', enrich)
    write(RESULTS / 'clusters.csv', cluster_rows(ids, phases))
    print(f'Biological validation tables: {RESULTS}', flush=True)


if __name__ == '__main__':
    run()
