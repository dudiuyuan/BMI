"""Rebuild English reports from saved statistics, without rerunning statistical analyses."""
from pathlib import Path
import csv,importlib.util,json,os,re,sys
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parents[1]
def load_module(name,p):
    sys.path.insert(0,str(p.parent))
    spec=importlib.util.spec_from_file_location(name,p)
    mod=importlib.util.module_from_spec(spec);sys.modules[name]=mod;spec.loader.exec_module(mod);return mod
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:rows=list(csv.DictReader(f))
    for row in rows:
        for k,v in row.items():
            if v in ['True','False']:row[k]=v=='True'
            elif v is not None and re.fullmatch(r'[-+]?\d+',v):row[k]=int(v)
            elif v is not None and re.fullmatch(r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?',v):row[k]=float(v)
    return rows
def main():
    p=ROOT/'biological_validation_20261127'/'go_enrichment_20261124'
    go=load_module('english_go_report',p/'run_analysis.py')
    go.report(read(p/'enrichment/all_tests.csv'),read(p/'enrichment/cluster_coverage.csv'),
        json.loads((p/'enrichment/summary.json').read_text(encoding='utf-8')),
        json.loads((p/'enrichment_no_shared/summary.json').read_text(encoding='utf-8')))
    p=ROOT/'biological_validation_20261127'
    bio=load_module('english_biological_report',p/'analyze.py')
    tables={basis:read(p/f'tables/{basis}_all_tests.csv') for basis in ['Process_coarse','Process_fine','Phase','GO_all']}
    bio.report(json.loads((p/'annotation_summary.json').read_text(encoding='utf-8')),tables,
        read(p/'tables/Spellman_membership.csv'),read(p/'tables/similarity_permutations.csv'),read(p/'tables/similarity_seed_summary.csv'))
    print('Rebuilt GO and biological-validation Markdown from saved tables.')
    p=ROOT/'gene_case_study_20261129'
    load_module('english_case_report',p/'make_report.py')
    print('Rebuilt the gene-case report and figures.')

if __name__=='__main__':main()
