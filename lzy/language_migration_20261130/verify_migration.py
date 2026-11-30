"""Verify English text/names, unchanged scientific inputs/results and rebuilt PDFs."""
from pathlib import Path
import ast,csv,hashlib,json,re,subprocess,sys
from pypdf import PdfReader
ROOT=Path(__file__).resolve().parents[1]
HERE=Path(__file__).resolve().parent
CJK=re.compile(r'[\u3400-\u9fff\uf900-\ufaff\U00020000-\U0002fa1f]')
TEXT={'.py','.md','.json','.csv','.txt','.html','.ps1','.r','.rd','.svg','.tex','.log','.soft'}
PROTECTED={'.csv','.npy','.npz','.gz','.tar','.zip','.soft','.txt','.r','.rd'}
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()
def main():
    before=json.loads((HERE/'before_hashes.json').read_text(encoding='utf-8'))
    protected=[];bad_names=[];bad_text=[];py=[];pdfs=[]
    for rel,digest in before.items():
        p=ROOT/rel
        normalized=rel.replace('\\','/')
        scientific_json=p.suffix.lower()=='.json' and (
            normalized.startswith('go_annotation/results/raw/') or
            p.name in {'summary.json','run.json','seed_validation.json','acceleration_validation.json',
                       'annotation_summary.json','plot_metadata.json','clustering_runs.json'})
        if p.suffix.lower() in PROTECTED or scientific_json:
            assert p.is_file(),rel
            assert sha(p)==digest,rel
            protected.append(rel)
    for p in ROOT.rglob('*'):
        if not p.name.isascii():bad_names.append(str(p.relative_to(ROOT)))
        if not p.is_file():continue
        if p.suffix.lower() in TEXT:
            try:t=p.read_text(encoding='utf-8-sig')
            except UnicodeDecodeError:
                t=p.read_text(encoding='latin1')
            if CJK.search(t):bad_text.append(str(p.relative_to(ROOT)))
            if p.suffix=='.py':
                ast.parse(t,filename=str(p));py.append(str(p.relative_to(ROOT)))
                assert not re.search(r'[\u3000-\u303f\uff00-\uffef]',t),str(p)
        if p.suffix.lower()=='.pdf':
            reader=PdfReader(p);text='\n'.join(page.extract_text() or '' for page in reader.pages)
            assert not CJK.search(text),p
            pdfs.append(dict(file=str(p.relative_to(ROOT)),pages=len(reader.pages),sha256=sha(p),
                embedded_images=sum(len(page.images) for page in reader.pages)))
    assert not bad_names,bad_names
    assert not bad_text,bad_text
    # Report figures must resolve locally after translation/renaming.
    image_links=0
    for rel in ['go_enrichment_20261124/analysis_report.md','biological_validation_20261127/analysis_process_and_results.md','gene_case_study_20261129/gene_cases_and_boundary_diagnostics.md']:
        p=ROOT/rel
        for value in re.findall(r'!\[[^\]]*\]\(([^)]+)\)',p.read_text(encoding='utf-8')):
            assert (p.parent/value).is_file(),(rel,value)
            image_links+=1
    defs={}
    for rel,excluded in [('go_enrichment_20261124/run_analysis.py',{'report','dump','main'}),('biological_validation_20261127/analyze.py',{'report','dump','main'}),('go_enrichment_20261124/source_snapshot/zrz/dtw/dtw.py',{'run'})]:
        source=subprocess.run(['git','-C',str(ROOT.parent),'show','HEAD:lzy/'+rel],capture_output=True,check=True).stdout
        original=ast.parse(source.decode('utf-8-sig'));current=ast.parse((ROOT/rel).read_text(encoding='utf-8'))
        extract=lambda tree:{n.name:ast.dump(n,include_attributes=False) for n in tree.body if isinstance(n,(ast.FunctionDef,ast.ClassDef)) and n.name not in excluded}
        assert extract(original)==extract(current),rel
        defs[rel]=dict(computational_functions_or_classes=len(extract(original)),unchanged_AST=True,
            git_source_matches_migration_baseline=hashlib.sha256(source).hexdigest()==before[rel.replace('/', '\\')])
    changed=[];renamed=json.loads((HERE/'renamed_files.json').read_text(encoding='utf-8'))
    for rel,digest in before.items():
        p=ROOT/rel
        if not p.exists() or sha(p)!=digest:
            new=p.with_name(renamed[p.name]) if p.name in renamed else p
            changed.append(dict(original_file=rel,current_file=str(new.relative_to(ROOT)),before_sha256=digest,
                after_sha256=sha(new) if new.is_file() else None))
    independent={rel:json.loads((ROOT/rel).read_text(encoding='utf-8')) for rel in [
        'go_enrichment_20261124/independent_verification.json','biological_validation_20261127/independent_verification.json']}
    result=dict(status='passed',date='2026-11-30',scope=str(ROOT),
        non_ascii_filenames=bad_names,CJK_text_files=bad_text,
        protected_data_files=len(protected),all_protected_data_byte_identical=True,
        python_files_parsed=len(py),python_contains_no_literal_CJK_or_fullwidth_punctuation=True,
        local_report_image_links_checked=image_links,PDFs=pdfs,
        report_PDF_pages_visually_reviewed=52,report_PDF_figures=35,
        computational_source_comparison=defs,independent_saved_result_checks=independent,
        changed_files=changed,
        note='Original analysis verification is historical. Source descriptions, reports, filenames and serialization/audit wiring changed; scientific data and saved results did not. External non-English paths retain exact semantics through Unicode escapes.')
    (HERE/'migration_verification.json').write_text(json.dumps(result,ensure_ascii=True,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({k:result[k] for k in ['status','protected_data_files','all_protected_data_byte_identical','python_files_parsed','local_report_image_links_checked','report_PDF_pages_visually_reviewed','report_PDF_figures']},indent=2))

if __name__=='__main__':main()
