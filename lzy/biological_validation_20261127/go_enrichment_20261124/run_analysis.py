"""Frozen team expression clustering, followed by conditional Spellman GO enrichment.

Run: python -B run_analysis.py
All new files stay below this script's directory. No network access is used.
"""
import os
os.environ.setdefault('MPLCONFIGDIR', str(__import__('pathlib').Path(__file__).resolve().parent / '.mplconfig'))
import csv
import hashlib
import json
import platform
import shutil
import sys
import time
from collections import Counter, defaultdict
from dataclasses import asdict
from pathlib import Path

sys.dont_write_bytecode = True
import numpy as np
import scipy
from scipy.spatial.distance import pdist, squareform
from scipy.stats import hypergeom, fisher_exact
from numba import set_num_threads
from accelerate_team import compile_modules, load, array_distance

HERE = Path(__file__).resolve().parent
ANALYSIS_ROOT = HERE.parents[1]
TEAM = ANALYSIS_ROOT.parent
METHODS = ['standard','time','time-dynamics','diagonal-time-dynamics','diagonal-time','euclidean','pearson']
K, SEED, N_INIT = 5, 42, 5
SOURCES = ['metrics.py','benchmark.py','summarize_results.py','zrz/dtw/dtw.py','zrz/dtw/euclidean.py',
           'zrz/dtw/pearson.py','xqf/xqf_clustering/k_medoids.py','xqf/xqf_clustering/cluster_analysis.py','xqf/clustering']


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def dump(p, obj):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(obj, ensure_ascii=True, indent=2) + '\n', encoding='utf-8')


def read(p):
    with p.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def write(p, fields, rows):
    p.parent.mkdir(parents=True, exist_ok=True)
    with p.open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)


def protected_files():
    result = {}
    for directory, dirs, files in os.walk(TEAM):
        dirs[:] = [d for d in dirs if d not in ['.git','.venv','__pycache__'] and Path(directory) / d != ANALYSIS_ROOT]
        for name in files:
            p = Path(directory) / name
            result[str(p.relative_to(TEAM))] = digest(p)
    return result


def bh(p):
    p = np.asarray(p, dtype=float)
    order = np.argsort(p, kind='stable')
    q = np.minimum.accumulate((p[order] * len(p) / np.arange(1,len(p)+1))[::-1])[::-1]
    result = np.empty(len(p)); result[order] = np.minimum(q, 1.)
    return result


def validate_acceleration(original, function, cfg_type, raw_cluster, fast_cluster, X, times):
    rng = np.random.default_rng(20261124)
    examples = [(X[a],X[b],times) for a,b in rng.integers(0,len(X),size=(40,2))]
    for T in [2,5,13,25]:
        t = np.cumsum(rng.uniform(.1,3.,T))
        examples += [(rng.normal(size=T),rng.normal(size=T),t), (np.zeros(T),np.ones(T),t)]
    errors = []
    for method in METHODS[:5]:
        c = original.Config(**original.MODES[method][1]); cfg = cfg_type(*asdict(c).values())
        for x,y,t in examples:
            expected = original.dtw_distance(list(x),list(y),list(t),c)
            observed = function(np.asarray(x),np.asarray(y),np.asarray(t),cfg)
            errors.append(abs(expected-observed))
            assert np.isclose(expected,observed,rtol=1e-12,atol=1e-12), (method,expected,observed)
            span=(t[-1]-t[0]) or 1.
            normalized=np.array([(v-t[0])/span for v in t])
            vx=np.array(original._speed(list(x),list(normalized)))
            vy=np.array(original._speed(list(y),list(normalized)))
            array_result=array_distance(np.asarray(x),np.asarray(y),normalized,vx,vy,cfg)
            errors.append(abs(expected-array_result))
            assert np.isclose(expected,array_result,rtol=1e-12,atol=1e-12)
    cluster_checks = 0
    for n in [6,12,30]:
        D = squareform(pdist(rng.normal(size=(n,5))))
        for seed in [0,11,42]:
            assert raw_cluster.k_medoids(D.tolist(),3,seed=seed) == fast_cluster.k_medoids(D,3,seed=seed)
            cluster_checks += 1
    for D in [np.zeros((8,8)), np.ones((8,8))-np.eye(8)]:
        assert raw_cluster.k_medoids(D.tolist(),3) == fast_cluster.k_medoids(D,3)
        cluster_checks += 1
    return dict(dtw_pairs=len(errors),max_absolute_error=max(errors),cluster_exact_checks=cluster_checks,
                arithmetic='Original-source JIT and equivalent array recurrence both checked; fastmath disabled; Python random.Random and main k_medoids unchanged')


def clustering():
    files = list((TEAM/'wpj').glob('predata/*/outputs/real/GSE3635/run01/processed/centered.csv'))
    files = [p for p in files if '__MACOSX' not in str(p)]
    assert len(files) == 1
    source = files[0]
    original, function, matrix, cfg_type, raw_cluster, fast_cluster = compile_modules(TEAM)
    ids,times,values = original.read_matrix(source)
    X,times = np.asarray(values),np.asarray(times)
    assert len(ids) == 6214 and X.shape[1] == 13
    # Do not read GO or phase labels until every expression clustering is frozen.
    validation = validate_acceleration(original,function,cfg_type,raw_cluster,fast_cluster,X,times)
    dump(HERE/'acceleration_validation.json',validation)
    set_num_threads(min(8,os.cpu_count() or 1))
    sys.modules['dtw'] = original
    euclidean = load('go_original_euclidean',TEAM/'zrz/dtw/euclidean.py')
    pearson = load('go_original_pearson',TEAM/'zrz/dtw/pearson.py')
    original_hashes = {name:digest(TEAM/name) for name in SOURCES}
    for name in SOURCES:
        dest = HERE/'source_snapshot'/name; dest.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(TEAM/name,dest)
    parameters = {m:asdict(original.Config(**original.MODES[m][1])) if m in original.MODES else {} for m in METHODS}
    configuration = dict(input=str(source),input_sha256=digest(source),genes=len(ids),timepoints=times.tolist(),
        preprocessing='wpj centered.csv unchanged; no additional scaling; differs from old E zscore/QC pipeline',
        k=K,seed=SEED,n_init=N_INIT,max_iter=100,parameters=parameters,source_sha256=original_hashes,
        choice='K=5 fixed before GO, matches xqf reference setting; not inferred true phase count; no GO parameter selection',
        python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__)
    config_path = HERE/'configuration.json'
    if config_path.exists():
        assert json.loads(config_path.read_text(encoding='utf-8')) == configuration, 'Settings changed; use a new directory'
    dump(config_path,configuration)
    write(HERE/'expression_input.csv',['gene_id']+[f't{int(t)}' for t in times],
          [dict(zip(['gene_id']+[f't{int(t)}' for t in times],[gene,*row])) for gene,row in zip(ids,X)])
    assignments, runs = {}, []
    for method in METHODS:
        folder = HERE/'clustering'/method; folder.mkdir(parents=True,exist_ok=True)
        predictions = folder/'assignments.csv'
        if predictions.exists() and (folder/'run.json').exists():
            run_info=json.loads((folder/'run.json').read_text())
            assert digest(predictions)==run_info['assignment_sha256'], 'Saved assignment integrity failure'
            assignments[method] = read(predictions)
            assert [r['gene_id'] for r in assignments[method]]==ids
            assert set(int(r['cluster_id']) for r in assignments[method])==set(range(K))
            runs.append(run_info)
            print(f'{method}: using frozen saved clustering',flush=True)
            continue
        started = time.perf_counter()
        distance_file = folder/'distance_matrix.npy'
        if distance_file.exists():
            D = np.load(distance_file)
            distance_seconds = None
        else:
            if method in original.MODES:
                cfg = cfg_type(*parameters[method].values())
                D = matrix(X,times,cfg)
            elif method == 'euclidean':
                D = squareform(pdist(X,'euclidean'))
            else:
                centered = X-X.mean(axis=1,keepdims=True)
                norm = np.linalg.norm(centered,axis=1)
                flat = np.sqrt((centered**2).mean(axis=1)) <= 1e-12*np.maximum(1.,np.abs(X).max(axis=1))
                normalized = centered/np.where(norm>0,norm,1)[:,None]
                D = np.clip(1-normalized@normalized.T,0.,2.)
                D[flat,:]=1.; D[:,flat]=1.; D[np.ix_(flat,flat)]=0.
                np.fill_diagonal(D,0.)
            distance_seconds = time.perf_counter()-started
            np.save(distance_file,D)
        assert np.isfinite(D).all() and np.all(D>=0) and np.array_equal(D,D.T) and np.all(np.diag(D)==0)
        # Baselines are numerically verified against supplied original scalar code.
        if method in ['euclidean','pearson']:
            f = euclidean.euclidean_distance if method=='euclidean' else pearson.pearson_distance
            for a,b in np.random.default_rng(42).integers(0,len(X),size=(100,2)):
                assert np.isclose(D[a,b],f(list(X[a]),list(X[b]),times),rtol=1e-12,atol=1e-12)
        print(f'{method}: distance matrix ready ({distance_seconds}s); clustering',flush=True)
        start = time.perf_counter()
        labels, medoids = fast_cluster.k_medoids(D,K,seed=SEED,n_init=N_INIT,max_iter=100)
        cluster_seconds = time.perf_counter()-start
        assert len(labels)==len(ids) and set(labels)==set(range(K)) and len(set(medoids))==K
        rows=[dict(gene_id=g,cluster_id=c,is_medoid=int(i in medoids)) for i,(g,c) in enumerate(zip(ids,labels))]
        write(predictions,['gene_id','cluster_id','is_medoid'],rows)
        write(folder/'medoids.csv',['cluster_id','gene_id']+[f't{int(t)}' for t in times],
            [dict(zip(['cluster_id','gene_id']+[f't{int(t)}' for t in times],[c,ids[i],*X[i]])) for c,i in enumerate(medoids)])
        run=dict(method=method,distance_seconds=distance_seconds,clustering_seconds=cluster_seconds,
                 objective=float(sum(D[i,medoids[c]] for i,c in enumerate(labels))),
                 cluster_sizes=dict(Counter(labels)),assignment_sha256=digest(predictions),
                 distance_sha256=digest(distance_file),medoid_gene_ids=[ids[i] for i in medoids])
        dump(folder/'run.json',run)
        assignments[method]=rows; runs.append(run)
        print(f'{method}: clusters {dict(Counter(labels))}',flush=True)
        del D
    dump(HERE/'clustering_runs.json',runs)
    return ids,assignments


def enrich(ids,assignments,exclude_shared=False):
    go_root=ANALYSIS_ROOT/'go_annotation/results'
    manifest=json.loads((go_root/'manifest.json').read_text(encoding='utf-8'))
    assert digest(go_root/'GO_long.csv')==manifest['output_sha256']['GO_long.csv']
    go=read(go_root/'GO_long.csv'); reference=read(go_root/'spellman800_input.csv')
    refs={r['gene_id'] for r in reference}
    terms=defaultdict(set); names={}; aspects={}
    shared={r['gene_id'] for r in read(go_root/'gene_audit.csv') if r.get('shared_entry')=='True'}
    if not shared:
        shared={g for group in manifest['stats'].get('shared_entries',{}).values() for g in group}
    for row in go:
        g,code=row['gene_id'],row['GO_code']
        if g in ids and (not exclude_shared or g not in shared):
            terms[code].add(g); names[code]=row['GO_meaning']; aspects[code]=row['GO_aspect']
    annotated=set().union(*terms.values())
    N=len(annotated)
    tested=sorted(t for t,genes in terms.items() if len(genes)>=3 and t not in ['GO:0008150','GO:0003674','GO:0005575'])
    rows,coverage=[],[]
    for method,pred in assignments.items():
        for cluster in range(K):
            full={r['gene_id'] for r in pred if int(r['cluster_id'])==cluster}
            group=full & annotated; n=len(group)
            coverage.append(dict(method=method,cluster_id=cluster,total_cluster_genes=len(full),
                spellman_genes=len(full&refs),GO_annotated_genes=n,background_N=N,annotation_fraction=n/len(full)))
            for code in tested:
                term_genes=terms[code]; hits=sorted(group&term_genes); a=len(hits); total=len(term_genes)
                b,c,d=n-a,total-a,N-n-total+a
                assert min(a,b,c,d)>=0
                rows.append(dict(method=method,cluster_id=cluster,GO_code=code,GO_meaning=names[code],
                    GO_aspect=aspects[code],a=a,b=b,c=c,d=d,cluster_n=n,background_N=N,background_K=total,
                    fold_enrichment=(a/n)/(total/N) if n else 0.,hit_genes=';'.join(hits)))
    p=hypergeom.sf(np.array([r['a'] for r in rows])-1,N,
                   np.array([r['background_K'] for r in rows]),np.array([r['cluster_n'] for r in rows]))
    assert np.isfinite(p).all()
    global_q=bh(p)
    for row,pv,q in zip(rows,p,global_q): row.update(p_value=float(pv),q_global=float(q))
    for method in METHODS:
        subset=[r for r in rows if r['method']==method]
        for row,q in zip(subset,bh([r['p_value'] for r in subset])): row['q_within_method']=float(q)
    for row in sorted(rows,key=lambda r:r['p_value'])[:20]+rows[::max(1,len(rows)//20)]:
        expected=fisher_exact([[row['a'],row['b']],[row['c'],row['d']]],alternative='greater').pvalue
        assert np.isclose(expected,row['p_value'],rtol=1e-10,atol=1e-300)
    assert np.allclose(bh([.01,.04,.03,1.]),[.04,.05333333333333334,.05333333333333334,1.])
    folder=HERE/('enrichment_no_shared' if exclude_shared else 'enrichment')
    rows.sort(key=lambda r:(r['method'],r['cluster_id'],r['q_global'],r['p_value'],r['GO_code']))
    fields=['method','cluster_id','GO_code','GO_meaning','GO_aspect','a','b','c','d','cluster_n','background_N',
            'background_K','fold_enrichment','p_value','q_global','q_within_method','hit_genes']
    write(folder/'all_tests.csv',fields,rows)
    significant=[r for r in rows if r['q_global']<.05 and r['fold_enrichment']>1]
    write(folder/'significant.csv',fields,significant)
    write(folder/'cluster_coverage.csv',list(coverage[0]),coverage)
    for method in METHODS:
        for cluster in range(K):
            write(folder/method/f'cluster_{cluster}.csv',fields,[r for r in rows if r['method']==method and r['cluster_id']==cluster])
    for r in reference:
        g=r['gene_id']
        r['in_expression']=g in ids; r['has_usable_GO']=g in annotated
        r['excluded_shared_entry']=exclude_shared and g in shared
    write(folder/'spellman_800_coverage.csv',list(reference[0]),reference)
    summary=dict(background_N=N,expression_genes=len(ids),spellman_in_expression=len(set(ids)&refs),
        total_terms=len(terms),tested_terms=len(tested),tests=len(rows),significant_tests=len(significant),
        release=manifest['uniprot_release'],minimum_background_term_genes=3,
        global_BH_family='all seven methods x five clusters x all tested GO terms (including zero hits)',
        universe='actual clustered genes with GO in the downloaded Spellman-only annotation table',
        exclude_shared=exclude_shared,excluded_shared_genes=sorted(shared&set(ids)) if exclude_shared else [],
        significant_by_method=dict(Counter(r['method'] for r in significant)))
    dump(folder/'summary.json',summary)
    dump(folder/'input_manifest.json',dict(GO_long_sha256=digest(go_root/'GO_long.csv'),
        GO_manifest_sha256=digest(go_root/'manifest.json'),GO_source=str(go_root),
        assignments={m:digest(HERE/'clustering'/m/'assignments.csv') for m in METHODS}))
    return rows,coverage,summary


def plots(assignments,rows,coverage):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    for method in METHODS:
        medoids=read(HERE/'clustering'/method/'medoids.csv')
        columns=[c for c in medoids[0] if c.startswith('t')]
        fig,ax=plt.subplots(figsize=(8,4))
        for r in medoids: ax.plot([float(c[1:]) for c in columns],[float(r[c]) for c in columns],marker='o',label=f"Cluster {r['cluster_id']}: {r['gene_id']}")
        ax.set(xlabel='Time (min)',ylabel='Centered expression',title=f'{method}: medoid expression trajectories')
        ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(HERE/'clustering'/method/'medoid_profiles.png',dpi=150); plt.close(fig)
    top=[]
    for method in METHODS:
        for cluster in range(K):
            hits=[r for r in rows if r['method']==method and r['cluster_id']==cluster and r['q_global']<.05 and r['GO_aspect']=='biological_process']
            if hits: top.append(min(hits,key=lambda r:(r['q_global'],r['p_value'])))
    if top:
        fig,ax=plt.subplots(figsize=(12,max(5,len(top)*.32)))
        labels=[f"{r['method']} C{r['cluster_id']}: {r['GO_meaning']}" for r in top]
        ax.barh(np.arange(len(top)),-np.log10([max(r['q_global'],1e-300) for r in top]))
        ax.set_yticks(np.arange(len(top)),labels,fontsize=8); ax.invert_yaxis()
        ax.set(xlabel='-log10(global BH q)')
        fig.suptitle('Top biological process per expression cluster\nConditional enrichment in GO-annotated Spellman genes',fontsize=12)
        fig.tight_layout(rect=(0,0,1,.92));fig.savefig(HERE/'top_GO_BP.png',dpi=180);plt.close(fig)


def report(rows,coverage,summary,sensitivity):
    lines=['# GSE3635 expression-trajectory clustering and GO enrichment','',
        'Analysis date: 2026-11-24. All new content is confined to this report directory; other team members files were read only.','',
        '## 1. Code review findings','',
        '**Clustering uses expression trajectories.** zrz/dtw/dtw.py reads gene_id and all time-point values and computes endpoint-to-endpoint global DTW for each gene pair. Local cost is squared expression error; some modes add time, rate and stretching penalties. Peak time is not used as a clustering feature, and neither GO nor Spellman phase is read. DTW produces distances, not cluster labels.',
        'xqf/xqf_clustering/k_medoids.py applies multistart alternating k-medoids: assign to the nearest medoid, then select the within-cluster gene minimizing total distance. With expression-DTW distances, the output groups similar trajectories. compare_k in cluster_analysis.py compares K using silhouette; other functions produce plots.',
        '**Different source copies:** in xqf/clustering (without a .py extension), labels[gene] = closest is outside the outer loop and may leave -1 labels. This analysis uses xqf/xqf_clustering/k_medoids.py, referenced by benchmark.py, whose indentation is correct. The extensionless copy is not used.','',
        '## 2. Roles of the three Python files','',
        '| File | Actual operation | Relationship to GO |','|---|---|---|',
        '| metrics.py | Implements Hubert-Arabie ARI and arithmetic-mean-entropy NMI without third-party libraries, comparing existing true and predicted labels via contingency counts; it is not a clustering algorithm. | Does not read GO. |',
        '| benchmark.py | Freezes and checks zrz distance code and xqf k-medoids; reads wpj simulated centered.csv; runs five DTW modes, Euclidean and Pearson. phase6 uses true_cluster/K=6, shape5 uses shape_cluster/K=5. Caches distances and predictions; joins truth after clustering to compute ARI/NMI and saves predictions, contingency counts, environment and source hashes. | Processes smoke/baseline/challenge/sweep simulations; does not automatically run real-data or GO analysis. |',
        '| summarize_results.py | Aggregates ARI/NMI and runtime means and sample SD across five data seeds 3100-3104 per condition; computes paired differences and wins/ties/losses versus standard. Outputs 280 condition summaries, paired and baseline tables, six PNG/SVG figure sets and an interpretation. | Does not recluster or process GO. SD is not a confidence interval. |','',
        'The full sweep has 100 data sets x 7 methods x 2 tasks = 1400 score rows, plus 14 baseline rows by default. The archived benchmark default --team-root points to an old location; explicitly use --team-root D:\\BMI\\project11\\lzy for this repository. This description does not claim that the simulated benchmark was run here.',
        'metrics.py was also compared with scikit-learn ARI/NMI on 160 cases; maximum error was approximately 4.65e-16. See metrics_validation.json.',
        'Distance modes were tuned using simulated ground-truth ARI, so the hyperparameters originated from supervised simulation selection. Real-data clustering and GO analysis did not use real phase labels for tuning.','',
        '## 3. Real-data clustering in this analysis','',
        'No real-data assignments generated by this zrz/xqf implementation were found, so clustering was run here. Assignments from the old independent Member E implementation were not presented as team-code results.',
        'Input: the wpj/predata data-preparation directory, outputs/real/GSE3635/run01/processed/centered.csv, with all 6214 genes x 13 time points. Centered expression is used directly, retaining amplitude differences, with no additional z-score and no restriction to the 800 genes. This differs from the old Member E analysis of 6136 genes with quality masking and z-score; the results are not interchangeable.',
        'All methods use K=5, seed=42, n_init=5 and max_iter=100. K=5 was fixed before GO analysis, matching the xqf plotting reference; it is neither an estimated optimal K nor a claim of five true phases. GO scores and phase were not used to select a mode, K or seed.',
        'To support a 6214-gene distance matrix, Numba executes an array recurrence equivalent to the original three-state DTW, reusing arrays and precomputing common times and local rates. Pairwise results were checked against the original function; two k-medoids helper functions were also compiled. The main k_medoids logic and Python random.Random were retained, and team source files were not modified. Original-function JIT validation replaces unsupported bisect with equivalent binary search. Euclidean/Pearson use vectorized calculations checked against the originals. See acceleration_validation.json. Accelerated timings are not original pure-Python benchmark timings.','',
        '| Method | C0 | C1 | C2 | C3 | C4 |','|---|---:|---:|---:|---:|---:|']
    for method in METHODS:
        sizes=[next(r['total_cluster_genes'] for r in coverage if r['method']==method and r['cluster_id']==c) for c in range(K)]
        lines.append('| '+method+' | '+' | '.join(map(str,sizes))+' |')
    lines += ['', '## 4. GO coverage and statistical methods','',
        f"Uses the previously downloaded UniProt {summary['release']} GO_long.csv, originally annotated only for the Spellman 800 list. Of 6214 clustered genes, {summary['spellman_in_expression']} belong to that list and {summary['background_N']} have usable GO. Other genes are not treated as GO-negative.",
        '**The question is conditional: among GO-annotated Spellman genes included in expression clustering, which functions are enriched in each cluster relative to that reference subset? This is not a full-background validation of all 6214 genes. That would require GO retrieval for every input gene under a common policy and a separate analysis.**',
        'Deduplicate by gene_id and GO_code; count a GO term once per gene. Retain BP/MF/CC and all original evidence types, including IEA, without calling all evidence experimental. Use only direct UniProt annotations, without ancestor propagation; exclude root terms. Genes, not long-table rows, are the statistical units.',
        f"Background N={summary['background_N']}; test the {summary['tested_terms']} terms with at least 3 background genes. All methods and clusters share the same term set, including zero-hit tests, for {summary['tests']} tests in total.",
        'For each cluster and GO term, a=inside/annotated, b=inside/not annotated, c=outside/annotated and d=outside/not annotated, restricted to the annotatable background. Use one-sided Fisher exact (greater), evaluated by the equivalent hypergeometric upper tail and checked against scipy fisher_exact on sampled cases.',
        'Main findings require global BH q_global<0.05 across 7 methods x 5 clusters x all terms, and fold_enrichment>1. Per-method q_within_method is also provided but must not replace the primary threshold. GO terms are hierarchical and statistically dependent. Results are exploratory biological support, not clustering accuracy; more significant terms do not establish a superior method.',
        'GO recommends a custom background of genes that could actually enter the tested set: https://geneontology.org/docs/go-enrichment-analysis/','',
        '## 5. Per-cluster results: main analysis','',
        'The table reports the most significant term per cluster. Cluster size refers to all expression genes; GO genes refers to the reference subset used in enrichment. Full BP/MF/CC results, contingency counts and hit genes are in enrichment/<method>/cluster_*.csv. Identical cluster numbers across methods do not identify the same biological group.','',
        '![Most significant biological process in each cluster](top_GO_BP.png)','',
        '| Method | Cluster | Cluster size | GO genes | Significant terms | Top GO term | Hits/GO genes | Fold | Global q |',
        '|---|---:|---:|---:|---:|---|---:|---:|---:|']
    for cov in coverage:
        hits=[r for r in rows if r['method']==cov['method'] and r['cluster_id']==cov['cluster_id'] and r['q_global']<.05 and r['fold_enrichment']>1]
        best=min(hits,key=lambda r:(r['q_global'],r['p_value'])) if hits else None
        cells=[cov['method'],str(cov['cluster_id']),str(cov['total_cluster_genes']),str(cov['GO_annotated_genes']),str(len(hits))]
        cells += ([best['GO_code']+' '+best['GO_meaning'],f"{best['a']}/{best['cluster_n']}",f"{best['fold_enrichment']:.2f}",f"{best['q_global']:.3g}"] if best else ['No globally significant enrichment','-','-','-'])
        lines.append('| '+' | '.join(cells)+' |')
    lines += ['', '### Main biological processes (BP)','']
    for method in METHODS:
        lines.append(f'**{method}**')
        lines.append('')
        lines.append(f'![{method}: actual medoid expression trajectories](clustering/{method}/medoid_profiles.png)')
        lines.append('')
        for c in range(K):
            hits=[r for r in rows if r['method']==method and r['cluster_id']==c and r['GO_aspect']=='biological_process' and r['q_global']<.05]
            hits.sort(key=lambda r:(r['q_global'],r['p_value']))
            text='; '.join(f"{r['GO_meaning']} ({r['GO_code']}, {r['a']}/{r['cluster_n']}, fold={r['fold_enrichment']:.2f}, q={r['q_global']:.3g})" for r in hits[:3])
            lines.append(f'- C{c}: '+(text or 'No BP term reached global q<0.05.'))
        lines.append('')
    lines += ['### Biological interpretation','',
        'At these fixed settings, some expression clusters have support for DNA repair, telomere recombination/maintenance, chromatin and cell-division functions. Failure to reach threshold does not establish absence of function. Some clusters contain only a few or a dozen annotatable GO genes, limiting power.',
        'C2 in both time-dynamics and diagonal-time-dynamics includes annotations for the MCM complex and DNA replication preinitiation-complex assembly, indicating concentration of known replication genes. GO supports functional consistency; coclustering cannot establish regulatory direction, causality or recovery of true cell-cycle phases.',
        'Some chromatin/nucleosome annotations involve histone genes sharing protein entries. Interpret them with the shared-entry exclusion sensitivity analysis below; repeated annotations are not independent validation. Use saved complete tables for counts and do not rank methods by significant-term counts.','',
        '## 6. Sensitivity to shared UniProt entries','',
        'The earlier UniProt audit found 11 historical genes sharing 5 protein entries, potentially creating nonindependent annotations. The main analysis retains exact original mappings; the supplementary analysis excludes all shared-entry genes present in expression data, using unchanged clusters.',
        f"Excluded genes: {', '.join(sensitivity['excluded_shared_genes'])}. Supplementary background N={sensitivity['background_N']}; {sensitivity['significant_tests']} significant combinations under the same global BH principle. The eligible term set is rebuilt, so individual q values are not directly comparable. Full results: enrichment_no_shared/.",'', 
        '| Method | Significant combinations: main | After shared-entry exclusion |','|---|---:|---:|']
    for method in METHODS:
        lines.append(f"| {method} | {summary['significant_by_method'].get(method,0)} | {sensitivity['significant_by_method'].get(method,0)} |")
    lines += ['', '## 7. Reproduction and files','',
        'Dependencies: Python, NumPy, SciPy, Numba and Matplotlib. Run `python -B run_analysis.py`. Saved real-data assignments and distances are reused; configuration or source changes are rejected rather than silently mixed. Results, configurations, source snapshots and input snapshots are retained here.',
        'configuration.json records parameters and team-source SHA256; enrichment/input_manifest.json records GO and assignment hashes. verification.json records precision, Fisher equivalence, coverage and checks that other team files were unchanged at the original run.',
        'Key files: clustering/<method>/assignments.csv, medoids.csv, medoid_profiles.png and distance_matrix.npy; enrichment/all_tests.csv, significant.csv, cluster_coverage.csv and per-cluster CSVs; enrichment_no_shared/; source_snapshot/.',
        'The repository-root simulation benchmark.py/summarize_results.py were not run here, and their default paths were not modified.','',
        '## 8. Scope and references','',
        'This is exploratory real-data analysis at fixed K and selected distance modes. There are no biological replicates, GO is not complete ground truth, and functional similarity does not establish regulatory causality. Reference-gene preselection, coexpression dependence, annotation coverage and shared entries affect interpretation. Centering retains amplitude effects in DTW/Euclidean; Pearson is amplitude-invariant.',
        '- Spellman PT et al. (1998), Molecular Biology of the Cell 9:3273–3297. https://doi.org/10.1091/mbc.9.12.3273',
        '- GSE3635 real data: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE3635',
        '- UniProt annotations and raw API snapshots: ../go_annotation/results/manifest.json. No new online GO retrieval was performed here.',
        '- GO background and enrichment interpretation: https://geneontology.org/docs/go-enrichment-analysis/','']
    (HERE/'analysis_report.md').write_text('\n'.join(lines),encoding='utf-8')


def main():
    # Preserve the historical snapshot and compare a fresh baseline within this run.
    before_path=HERE/'protected_sources_before_current.json'
    before=protected_files()
    dump(before_path,before)
    ids,assignments=clustering()
    rows,coverage,summary=enrich(ids,assignments)
    _,_,sensitivity=enrich(ids,assignments,True)
    plots(assignments,rows,coverage)
    report(rows,coverage,summary,sensitivity)
    after=protected_files()
    assert before==after, 'Files outside the authorized destination changed; inspect snapshot'
    dump(HERE/'verification.json',dict(status='passed',protected_files=len(before),other_members_unchanged=True,
        acceleration=json.loads((HERE/'acceleration_validation.json').read_text()),
        fisher_vs_hypergeometric_checked=True,BH_known_example_checked=True,main=summary,sensitivity=sensitivity,
        dependencies=dict(numpy=np.__version__,scipy=scipy.__version__),
        new_files={str(p.relative_to(HERE)):digest(p) for p in HERE.rglob('*') if p.is_file() and p.name not in ['verification.json'] and '.mplconfig' not in str(p)}))
    print(json.dumps(summary,ensure_ascii=True,indent=2),flush=True)
    print('Report: '+str(HERE/'analysis_report.md'),flush=True)


if __name__=='__main__':
    main()
