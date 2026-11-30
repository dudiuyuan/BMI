"""Translate remaining generators, presentation strings and report paths."""
from pathlib import Path
import ast,json,re,sys
from translate_sources import ROOT,CJK,patch_lines

def main():
    case=ROOT/'gene_case_study_20261129/make_report.py'
    text=case.read_text(encoding='utf-8')
    start=text.find("report=f'''")
    if start>=0:
        end=text.index("'''",start+11)+3
        replacement="""report=(ROOT/'case_report_template.md').read_text(encoding='utf-8')
report=report.replace('$CLUSTER_TABLE$',cluster_table).replace('$CORRELATION_TABLE$',corr_table)
report=report.replace('$ARI$',f'{s["reclustering_ARI"]:.3f}').replace('$RETENTION$',f'{s["matched_cluster_retention"]:.1%}')"""
        text=text[:start]+replacement+text[end:]
    lines=text.splitlines()
    for i,line in enumerate(lines):
        if line.startswith('cluster_table='):
            lines[i]="cluster_table=mdtable(['Archived cluster','Medoid','Three nearest DTW neighbors (ordered)'],[[f'C{c}',sym(m['medoids'][c]),', '.join(sym(g) for g in m['top3'][c])] for c in range(5)])"
        elif line.startswith('corr_table='):
            lines[i]="corr_table=mdtable(['Gene pair','3635: all 13','3635: no 10 min','4987 run01: no 105','4987 run02: no 105'],[[r['symbol_a']+' / '+r['symbol_b']]+[f'{float(r[k]):.3f}' for k in ['r_GSE3635','r_GSE3635_no_t10','r_GSE4987_run01_no105','r_GSE4987_run02_no105']] for r in cases])"
        elif line.startswith('(ROOT/') and 'write_text(report' in line:
            lines[i]="(ROOT/'gene_cases_and_boundary_diagnostics.md').write_text(report,encoding='utf-8')"
    text='\n'.join(lines)+'\n';assert not CJK.search(text);ast.parse(text);case.write_text(text,encoding='utf-8')
    p=ROOT/'go_enrichment_20261124/source_snapshot/benchmark.py'
    t=p.read_text(encoding='utf-8')
    # Keep the exact external filesystem path values while removing literal CJK from Python.
    t=''.join('\\u%04x'%ord(c) if CJK.match(c) else c for c in t)
    ast.parse(t);p.write_text(t,encoding='utf-8')
    patch_lines('go_enrichment_20261124/source_snapshot/zrz/dtw/dtw.py',{
30:"    'standard': ('Standard DTW without penalties', {}),",
31:"    'time': ('Time penalty', {'time_penalty': 2}),",
32:"    'time-dynamics': ('Time penalty + expression change rate', {'extend_penalty': 0.05, 'time_penalty': 0.5, 'dynamics': 0.3}),",
33:"    'diagonal-time-dynamics': ('Diagonal window + time penalty + expression change rate',",
35:"    'diagonal-time': ('Diagonal window + time penalty', {'window': 0.1667, 'extend_penalty': 0.05, 'time_penalty': 2}),",
155:"            shown = ', '.join(f'{k}={v:g}' for k, v in params.items()) or 'All penalties disabled'"})
    patch_lines('go_enrichment_20261124/source_snapshot/summarize_results.py',{
237:'    lines = ["# Project 11: first formal simulation benchmark", "",',
238:r'''             f"Score rows: {len(rows)}; baseline: {len(baseline)}; formal sweep: {sum(row['dataset_group']=='sweep' for row in rows)}.",''',
239:'             "Uses seven final zrz distances and xqf alternating k-medoids with centered input, clustering seed=42, n_init=5, max_iter=100.",',
240:'             "ARI/NMI join retained genes by ID. +/- denotes sample SD across five data seeds, not confidence intervals.", "",',
241:'             "## Main observations", ""]',
247:r'''        lines.append(f"Six-class task, {factor}={high:g}: standard DTW ARI={standard['ari_mean']:.3f}+/-{standard['ari_sd']:.3f}; "''',
248:r'''                     f"highest observed mean among seven methods: {best['method']}, {best['ari_mean']:.3f}+/-{best['ari_sd']:.3f}. "''',
249:'                     "This describes one condition, not general optimality or statistical significance.")',
253:'    lines += ["", "The two label targets show different tradeoffs. At maximum stretch in the five-class shape task, "',
254:r'''              f"standard DTW ARI={shape_standard['ari_mean']:.3f}+/-{shape_standard['ari_sd']:.3f}; "''',
255:r'''              f"highest mean among four modified configurations: {shape_best_modification['method']}, "''',
257:'              "This is compatible with penalties preserving phase but constraining shape alignment. Scores alone do not establish an error mechanism; inspect composition tables.",',
258:'              "Pearson is more robust to large amplitude differences, consistent with amplitude-invariant correlation distance; it can also ignore biologically meaningful intensity differences."]',
259:"    for task, description in [('phase6', 'Six-class phase task (K=6)'), ('shape5', 'Five-class shape task (K=5)')]:",
260:'        lines += ["", f"## {description}: ARI at each maximum perturbation level", "",',
261:'                  "| Method | Noise 0.25 | Shift 0.16 | Amplitude logSD 0.6 | Missing 0.31 | Stretch logSD 0.4 |",',
266:'    lines += ["", "## Paired comparison with standard DTW", "",',
267:'              "Each difference uses the same data seed and task: method score minus standard. Individual differences: paired_runs.csv; summaries: paired_vs_standard.csv.", "",',
268:'              "| Six-class task: maximum noise 0.25 | ARI difference mean +/- SD | Wins/ties/losses across five seeds |", "| --- | ---: | ---: |"]',
272:'    lines += ["", "## Baseline: development data, reported separately", "", "Baseline participated in parameter selection and is not an independent final test. One fixed clustering seed need not equal the earlier average across 20 clustering seeds.", "",',
273:'              "| Method | Six-class ARI | Six-class NMI | Five-class ARI | Five-class NMI |", "| --- | ---: | ---: | ---: | ---: |"]',
279:'    lines += ["", "## Runtime, filtering and interpretation limits", "",',
280:r'''              f"- Maximum missingness retains {min(int(row['n_genes']) for row in missing)}-{max(int(row['n_genes']) for row in missing)} / 150 genes. Scores use each retained set; sample changes must be considered.",''',
281:'              "- Distance and clustering times are separate and plotted on logarithmic axes. Both tasks reuse one distance matrix, so their times must not be summed. Repeated base inputs retain measured time with measurement_id/cache markers; reuse is not zero algorithm runtime.",',
282:'              "- Each condition has five independent simulations but one fixed external clustering seed. Five internal starts are not five data sets. This version does not independently quantify initialization sensitivity.",',
283:'              "- The 100 directories include repeated base conditions and only 80 distinct matrices. Do not average all scores into overall accuracy or treat all 100 as independent replicates.",',
284:'              "- Parameters were selected for six-class labels; the five-class task is supplementary. It merges early/late peaks, giving broad_peak 50/150 genes before cleaning and 25 per other class.",',
285:'              "- Some modes change multiple parameters. Scores characterize complete configurations, not isolated contributions of a dynamics term or window.",',
286:'              "- The flat/noise class is a zero template plus noise, without a common dynamic shape. High noise causes true-class overlap.",',
287:'              "- Runtime is a single measurement on this machine, without claims of stable or significant fine speed differences.",',
288:'              "- No N/T scaling, real-GEO biological validation or new parameter search is performed. Real-data support and simulated ARI/NMI are separate evaluations.", "",',
289:'              "## Inspecting errors", "",',
290:'              "Inspect phase6/shape5 predictions and composition counts under ../predictions/<dataset_id>/<method>/. Check early/late merging, class splitting and flat-class contamination; equal ARI can hide different errors.", "",',
291:'              "## Key files", "", "- summary.csv: 280 conditions with means, sample SD and retained counts.",',
292:'              "- paired_runs.csv: individual paired differences from standard DTW for matched data seeds.", "- paired_vs_standard.csv: 240 condition-level paired summaries.",',
293:'              "- figures/: six PNGs with SVG counterparts, covering ARI/NMI for both tasks and six-class distance/clustering runtimes.", "",',
294:'              "Interpretation is generated from measured scores for team review. Review before formal submission and disclose AI assistance as required by the course."]',
295:'    (output / "results_interpretation.md").write_text("\\n".join(lines) + "\\n", encoding="utf-8")'})
    names={
      '\u5206\u6790\u62a5\u544a.md':'analysis_report.md',
      '\u5206\u6790\u8fc7\u7a0b\u4e0e\u7ed3\u679c.md':'analysis_process_and_results.md',
      '\u57fa\u56e0\u6848\u4f8b\u4e0e\u6781\u503c\u8bca\u65ad\u62a5\u544a.md':'gene_cases_and_boundary_diagnostics.md',
      '\u5206\u6790\u8fc7\u7a0b\u4e0e\u7ed3\u679c_\u542b\u56fe\u7248.pdf':'analysis_process_and_results_with_figures.pdf',
      '\u57fa\u56e0\u6848\u4f8b\u4e0e\u6781\u503c\u8bca\u65ad\u62a5\u544a_\u542b\u56fe\u7248.pdf':'gene_cases_and_boundary_diagnostics_with_figures.pdf'}
    for rel in ['gene_case_study_20261129/output/pdf/render_reportlab.py','biological_validation_20261127/output/pdf/render_reportlab.py','biological_validation_20261127/output/pdf/export_pdf.py']:
        p=ROOT/rel;t=p.read_text(encoding='utf-8')
        for old,new in names.items():t=t.replace(old,new)
        if p.name=='export_pdf.py':
            t=t.replace('lang="zh-CN"','lang="en"').replace('Biological validation - \u5206\u6790\u8fc7\u7a0b\u4e0e\u7ed3\u679c','Biological validation - methods and results').replace("assert '\u6570\u636e' in extracted","assert 'data' in extracted.lower()")
            # Regenerate HTML without relying on a browser process for PDF export.
            a=t.index("    command=['C:/Program Files")
            b=t.index("    assert SOURCE.read_bytes()",a)
            t=t[:a]+"    from render_reportlab import run\n    run()\n"+t[b:]
        else:
            lines=t.splitlines()
            for i,l in enumerate(lines):
                if CJK.search(l):
                    if 'drawRightString' in l:lines[i]="    canvas.drawRightString(w-15*mm,8*mm,f'Page {doc.page}');canvas.restoreState()"
                    elif 'doc=BaseDocTemplate' in l:lines[i]="    doc=BaseDocTemplate(str(PDF),pagesize=A4,title='Biological validation: methods and results',author='Project 11',"
                    elif 'story.append(Paragraph(' in l:lines[i]="                story.append(Paragraph('Portable English edition: all figures and fonts are embedded.',CAPTION))"
                    elif 'for phrase in' in l:lines[i]=l.replace('\u6570\u636e','data')
                    else:raise AssertionError((rel,i,l))
            t='\n'.join(lines)+'\n'
            t=t.replace('C:/Windows/Fonts/msyh.ttc','C:/Windows/Fonts/arial.ttf').replace('C:/Windows/Fonts/msyhbd.ttc','C:/Windows/Fonts/arialbd.ttf')
            t=t.replace("wordWrap='CJK'","wordWrap=None").replace('embedded_chinese_fonts=True','embedded_fonts=True')
            t=t.replace('Portable PDF with embedded Chinese fonts','Portable PDF with embedded English fonts')
        assert not CJK.search(t),rel;ast.parse(t);p.write_text(t,encoding='utf-8')
    for p in list(ROOT.rglob('*')):
        if p.is_file() and p.name in names:
            target=p.with_name(names[p.name]);assert not target.exists(),target;p.rename(target)
    # Escape historical external paths in JSON rather than renaming other members' directories.
    for p in ROOT.rglob('*.json'):
        t=p.read_text(encoding='utf-8-sig')
        if not CJK.search(t):continue
        for old,new in names.items():t=t.replace(old,new)
        p.write_text(json.dumps(json.loads(t),ensure_ascii=True,indent=2)+'\n',encoding='utf-8')
    for p in ROOT.rglob('*.py'):
        t=p.read_text(encoding='utf-8-sig')
        if 'ensure_ascii=True' in t:
            t=t.replace('ensure_ascii=True','ensure_ascii=True');p.write_text(t,encoding='utf-8')
        assert not CJK.search(t),p
        ast.parse(t)
    (Path(__file__).parent/'renamed_files.json').write_text(json.dumps(names,ensure_ascii=True,indent=2),encoding='utf-8')
    print('Translated remaining Python sources and renamed five report files.')

if __name__=='__main__':main()
