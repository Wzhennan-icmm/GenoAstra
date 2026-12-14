from pathlib import Path
import csv,subprocess,hashlib,json,collections
url='https://ftp.ncbi.nlm.nih.gov/genomes/genbank/plant/assembly_summary.txt'
data=subprocess.check_output(['curl','-sfSL','--max-time','140','--retry','2',url])
print('HEADER', data[:270])
header=[l for l in data.decode().splitlines() if 'assembly_accession\tbioproject' in l][0].lstrip('# ').split('\t')
rows=[dict(zip(header,l.split('\t'))) for l in data.decode().splitlines() if len(l.split('\t'))>8 and not l.startswith('#') and l.split('\t')[7].split()[0] in ('Oryza','Leersia')]
fields='assembly_accession bioproject biosample organism_name infraspecific_name isolate refseq_category assembly_level genome_rep seq_rel_date asm_name submitter ftp_path genome_size'.split()
assert len(rows)>100
with Path('ncbi.tsv').open('w') as f:
    writer=csv.DictWriter(f,fieldnames=fields,delimiter='\t',extrasaction='ignore',lineterminator='\n')
    writer.writeheader();writer.writerows(rows)
c=collections.Counter((' '.join(r['organism_name'].split()[:2]),r['assembly_level']) for r in rows)
with Path('nr_summary.tsv').open('w') as f:
    print('name_prefix\tlevel\trecords',file=f)
    for (n,t),count in sorted(c.items()):print(n,t,count,sep='\t',file=f)
print('TOTAL',len(rows))
for r in rows:
    if not r['organism_name'].startswith(('Oryza sativa','Oryza glaberrima','Oryza barthii','Oryza rufipogon','Oryza nivara')) and r['assembly_level'] in ('Chromosome','Complete Genome'):
        print('GENOME',*[r[k] for k in ['organism_name','assembly_accession','asm_name','infraspecific_name','seq_rel_date','genome_size']])
Path('catalog.json').write_text(json.dumps(dict(url=url,raw_sha256=hashlib.sha256(data).hexdigest(),records=len(rows),filters='GenBank plant inventory, genus Oryza or Leersia. No filter by ploidy, reuse of material, release, or publication.'),indent=2))
