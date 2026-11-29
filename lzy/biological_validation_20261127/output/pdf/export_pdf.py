"""Render the existing Markdown report and embedded figures to a portable PDF."""
from pathlib import Path
import base64,hashlib,html,json,re,subprocess

ROOT=Path(__file__).resolve().parents[2]
OUT=Path(__file__).resolve().parent
SOURCE=ROOT/'分析过程与结果.md'
PDF=OUT/'分析过程与结果_含图版.pdf'
METHODS=['standard','time','time-dynamics','diagonal-time-dynamics','diagonal-time','euclidean','pearson']


def inline(text):
    text=html.escape(text)
    text=re.sub(r'`([^`]+)`',r'<code>\1</code>',text)
    text=re.sub(r'\*\*([^*]+)\*\*',r'<strong>\1</strong>',text)
    text=re.sub(r'\[([^\]]+)\]\((https?://[^)]+)\)',r'<a href="\2">\1</a>',text)
    return text


def figure(path,caption):
    svg=path.with_suffix('.svg')
    if svg.exists():path=svg
    assert path.exists(),path
    mime='image/svg+xml' if path.suffix=='.svg' else 'image/png'
    data=base64.b64encode(path.read_bytes()).decode()
    return f'<figure><img src="data:{mime};base64,{data}" alt="{html.escape(caption)}"><figcaption>{html.escape(caption)}</figcaption></figure>'


def convert():
    source_bytes=SOURCE.read_bytes()
    lines=source_bytes.decode('utf-8-sig').splitlines()
    blocks=[];i=0;image_count=0
    while i<len(lines):
        line=lines[i].strip()
        if not line:i+=1;continue
        if line.startswith('```'):
            code=[];i+=1
            while i<len(lines) and not lines[i].startswith('```'):
                code.append(lines[i]);i+=1
            blocks.append('<pre>'+html.escape('\n'.join(code))+'</pre>');i+=1;continue
        if line.startswith('|'):
            rows=[]
            while i<len(lines) and lines[i].strip().startswith('|'):
                values=[c.strip() for c in lines[i].strip().strip('|').split('|')]
                if not all(re.fullmatch(r':?-+:?',c) for c in values):rows.append(values)
                i+=1
            head='<thead><tr>'+''.join('<th>'+inline(c)+'</th>' for c in rows[0])+'</tr></thead>'
            body='<tbody>'+''.join('<tr>'+''.join('<td>'+inline(c)+'</td>' for c in row)+'</tr>' for row in rows[1:])+'</tbody>'
            blocks.append('<table>'+head+body+'</table>');continue
        match=re.fullmatch(r'!\[([^\]]*)\]\(([^)]+)\)',line)
        if match:
            caption,relative=match.groups()
            if relative.endswith(('Process_coarse_phi_balloon.png','Phase_phi_balloon.png')):
                prefix='Process_coarse' if 'Process_coarse' in relative else 'Phase'
                for method in METHODS:
                    blocks.append(figure(ROOT/'figures'/f'{prefix}_phi_{method}.png',f'{caption} / {method}'))
                    image_count+=1
            else:
                blocks.append(figure(ROOT/relative,caption));image_count+=1
            i+=1;continue
        match=re.match(r'^(#{1,4})\s+(.+)',line)
        if match:
            level=len(match[1]);blocks.append(f'<h{level}>{inline(match[2])}</h{level}>');i+=1;continue
        if line.startswith('- '):
            items=[]
            while i<len(lines) and lines[i].strip().startswith('- '):
                items.append('<li>'+inline(lines[i].strip()[2:])+'</li>');i+=1
            blocks.append('<ul>'+''.join(items)+'</ul>');continue
        paragraph=[line];i+=1
        while i<len(lines) and lines[i].strip() and not lines[i].lstrip().startswith(('#','|','![','```','- ')):
            paragraph.append(lines[i].strip());i+=1
        blocks.append('<p>'+inline(' '.join(paragraph))+'</p>')
    css='''
    @page {size:A4; margin:16mm 15mm 17mm; @bottom-center {content:counter(page);font-size:8pt;color:#64748b;}}
    * {box-sizing:border-box} body {font-family:"Microsoft YaHei","SimSun",sans-serif;font-size:10pt;line-height:1.65;color:#182537;margin:0;}
    h1 {font-size:21pt;line-height:1.4;color:#142e4c;border-bottom:2px solid #2c6c9f;padding-bottom:4mm;margin:0 0 7mm;}
    h2 {font-size:14pt;line-height:1.45;color:#164873;margin:8mm 0 3mm;break-after:avoid;}
    h3 {font-size:11.5pt;color:#164873;break-after:avoid;margin:6mm 0 2mm;}
    p {margin:0 0 3mm;orphans:3;widows:3;overflow-wrap:anywhere;}
    code,pre {font-family:Consolas,"Microsoft YaHei",monospace;font-size:9pt;} code {background:#f2f5f8;padding:0 2px;}
    pre {white-space:pre-wrap;overflow-wrap:anywhere;background:#f3f6fa;padding:4mm;border-left:2px solid #9bb6cd;break-inside:avoid;}
    table {border-collapse:collapse;table-layout:fixed;width:100%;font-size:8pt;line-height:1.5;margin:4mm 0 5mm;}
    thead {display:table-header-group;} tr {break-inside:avoid;} th,td {border:1px solid #ccd6df;padding:2mm;vertical-align:top;overflow-wrap:anywhere;}
    th {background:#eaf1f7;color:#173d60;font-weight:600;} tbody tr:nth-child(even){background:#f8fafc;}
    figure {margin:5mm 0 6mm;break-inside:avoid;} img {display:block;width:100%;height:auto;max-height:237mm;object-fit:contain;}
    figcaption {font-size:8pt;color:#56677b;line-height:1.4;text-align:center;margin-top:2mm;} a{color:#1b5b88;text-decoration:none;}
    '''
    document='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>Biological validation - 分析过程与结果</title><style>'+css+'</style><body>'+''.join(blocks)+'</body></html>'
    target=OUT/'print_report.html';target.write_text(document,encoding='utf-8')
    command=['C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe','--headless','--disable-gpu',
        '--no-pdf-header-footer','--allow-file-access-from-files','--no-first-run',
        '--user-data-dir='+str(OUT/'tmp/edge_profile'),'--print-to-pdf='+str(PDF),target.as_uri()]
    result=subprocess.run(command,capture_output=True,timeout=120)
    if result.returncode or not PDF.exists():
        raise RuntimeError(result.stderr.decode(errors='replace'))
    assert SOURCE.read_bytes()==source_bytes,'Source Markdown changed'
    from pypdf import PdfReader
    reader=PdfReader(PDF)
    extracted='\n'.join(page.extract_text() for page in reader.pages)
    assert '数据' in extracted and 'GO' in extracted and '362' in extracted
    metadata=dict(source_sha256=hashlib.sha256(source_bytes).hexdigest(),source_unchanged=True,
        embedded_figures=image_count,pages=len(reader.pages),pdf_bytes=PDF.stat().st_size,
        pdf_sha256=hashlib.sha256(PDF.read_bytes()).hexdigest(),
        note='Two seven-panel overview figures expanded to their equivalent individual-method figures for legibility')
    (OUT/'export_verification.json').write_text(json.dumps(metadata,indent=2),encoding='utf-8')
    print(json.dumps(metadata,indent=2))


if __name__=='__main__':convert()
