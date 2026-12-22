from pathlib import Path
import urllib.request as www, csv, re
from concurrent.futures import ThreadPoolExecutor
def read(url):
    with www.urlopen(url,timeout=30) as response: return response.read().decode()
def check(row):
    acc, code = row['accession'],row['code']
    url=row['url']
    rel=url.rsplit('/',1)[0]
    source=rel+'/'+rel.split('/')[-1]+'_assembly_report.txt'
    name,level,chrom='','',''
    try:
        data=read(source)
        for line in data.splitlines():
            if line.startswith('# Organism name:'):name=line.split(':',1)[1].strip()
            if line.startswith('# Assembly level:'):level=line.split(':',1)[1].strip()
            if line.startswith('#') or not line:continue
            s=line.split('\t')
            if s[1]=='assembled-molecule' and s[2].lower().removeprefix('chr').removeprefix('lg') in ('1','01','1a','1b'):
                chrom+=s[4 if acc.startswith('GCA') else 6]+':'+s[8]+','
        return [code,acc,name,level,chrom.rstrip(','),source]
    except Exception as e:
        try:
            prefix=rel.rsplit('/',1)[0]+'/'
            link=next(v for v in re.findall('href="(.*?)"',read(prefix)) if v.startswith(acc+'_'))
            print('FOUND',code,prefix+link,flush=True)
        except Exception:pass
        return [code,acc,'FAILED '+str(e),'','',source]
base=Path(__file__).parent
p=[*csv.DictReader(open(base/'panel.tsv'),delimiter='\t'),*csv.DictReader(open(base/'archive.tsv'),delimiter='\t')]
rows=list({r['accession']:r for r in p}.values())
with ThreadPoolExecutor(3) as ex:
    for row in ex.map(check,rows):print('META\t'+'\t'.join(row),flush=True)
