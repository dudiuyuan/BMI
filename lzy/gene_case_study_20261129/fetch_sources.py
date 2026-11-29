"""Download public GEO and versioned BioGRID evidence, preserving raw files."""
from pathlib import Path
import hashlib,json,time,urllib.request,zipfile
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parent
DATA=ROOT/'sources'
SOURCES={
 'GSE4987_series_matrix.txt.gz':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE4nnn/GSE4987/matrix/GSE4987_series_matrix.txt.gz',
 'BIOGRID-ORGANISM-5.0.263.tab3.zip':'https://downloads.thebiogrid.org/Download/BioGRID/Release-Archive/BIOGRID-5.0.263/BIOGRID-ORGANISM-5.0.263.tab3.zip'}


def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()


def fetch():
    DATA.mkdir(parents=True,exist_ok=True)
    manifest=[]
    old=DATA/'download_manifest.json'
    records=json.loads(old.read_text()) if old.exists() else []
    for name,url in SOURCES.items():
        target=DATA/name
        saved=next((r for r in records if r['file']==name),None)
        if target.exists() and saved:
            assert sha(target)==saved['sha256'];manifest.append(saved);continue
        for attempt in range(3):
            try:
                request=urllib.request.Request(url,headers={'User-Agent':'Project11-reproducible-gene-case-study/1.0'})
                with urllib.request.urlopen(request,timeout=120) as response:
                    headers=dict(response.headers);final_url=response.url
                    size=0;milestone=0
                    with target.with_suffix(target.suffix+'.part').open('wb') as f:
                        while True:
                            chunk=response.read(1024*1024)
                            if not chunk:break
                            f.write(chunk);size+=len(chunk)
                            if size//(20*1024*1024)>milestone:
                                milestone=size//(20*1024*1024);print(f'{name}: {size//(1024*1024)} MiB downloaded',flush=True)
                expected=next((v for k,v in headers.items() if k.lower()=='content-length'),None)
                if expected:assert size==int(expected)
                target.with_suffix(target.suffix+'.part').replace(target)
                break
            except Exception:
                if attempt==2:raise
                time.sleep(2**attempt)
        record=dict(file=name,url=url,final_url=final_url,headers=headers,bytes=target.stat().st_size,
                    sha256=sha(target),retrieved_at_utc=datetime.now(timezone.utc).isoformat())
        manifest.append(record);old.write_text(json.dumps(manifest,indent=2),encoding='utf-8')
        print(f'Complete {name}: {record["bytes"]} bytes',flush=True)
    with zipfile.ZipFile(DATA/'BIOGRID-ORGANISM-5.0.263.tab3.zip') as archive:
        members=[n for n in archive.namelist() if 'Saccharomyces_cerevisiae_S288c' in n and n.endswith('.txt')]
        assert len(members)==1,members
        destination=DATA/Path(members[0]).name
        if not destination.exists():
            with archive.open(members[0]) as src,destination.open('wb') as out:
                while True:
                    b=src.read(4*1024*1024)
                    if not b:break
                    out.write(b)
        (DATA/'yeast_extraction.json').write_text(json.dumps(dict(archive='BIOGRID-ORGANISM-5.0.263.tab3.zip',member=members[0],
             file=destination.name,bytes=destination.stat().st_size,sha256=sha(destination)),indent=2),encoding='utf-8')
        print('Extracted '+destination.name,flush=True)


if __name__=='__main__':fetch()
