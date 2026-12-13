"""Independent synthetic-window checks for GenoAstra sample_loci.

Run: python3 -B test_loci_oracle.py /path/to/GenoAstra/scripts/mumsyn.py
Temporary fixtures are discarded at exit.
No MAFFT, IQ-TREE, BPP or aligner is called. Inputs model filtered delta files.
"""
import argparse, csv, gzip, hashlib, importlib.util, io, json, random, sys, tempfile
from contextlib import redirect_stderr
from pathlib import Path
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
cli = argparse.ArgumentParser(description=__doc__)
cli.add_argument("program", nargs="?", type=Path, default=HERE.parent/"scripts/mumsyn.py")
program = cli.parse_args().program.resolve()
sys.dont_write_bytecode = True
sys.path.insert(0,str(program.parent))
spec = importlib.util.spec_from_file_location("mumsyn", program)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)
checks = []
def check(name, passed, detail, failure="FAIL"):
    status="PASS" if passed else failure
    checks.append(dict(test=name, status=status, detail=detail))
    print(status,name,detail)

def rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
def dna(n):
    return "".join(random.Random(131+n).choices("ATGC",k=n))
def block(r,q,a,b,c,d,errors=0,gaps=()):
    return r,q,a,b,c,d,errors,gaps
def full(n,r="chr1",q="chr1"):
    return block(r,q,1,n,1,n)
def fasta(path):
    parsed={}
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            k=line[1:]
            assert k not in parsed
            parsed[k]=""
        else: parsed[k]+=line
    return parsed
def run(genomes,pairs,L=20,n=1,ref=None,seed=1,frac=.05,strict=False,gap=0):
    with tempfile.TemporaryDirectory() as temp:
        out=Path(temp)
        (out/"pairs").mkdir()
        (out/"phylo").mkdir()
        state={"genomes":[],"pairs":[]}
        for i,(label,recs) in enumerate(genomes.items()):
            path=out/(label+(".fa.gz" if i==1 else ".fa"))
            if isinstance(recs,str): recs=[("chr1",recs)]
            if isinstance(recs,dict): recs=list(recs.items())
            with (gzip.open if i==1 else open)(path,"wt") as f:
                for key,s in recs:
                    f.write(">"+key+" description ignored\n")
                    for j in range(0,len(s),13): f.write(s[j:j+13]+"\n")
            state["genomes"].append(dict(name=label,path=str(path),seqs=mod.index_fasta(str(path))))
        sizes={g["name"]:dict(g["seqs"]) for g in state["genomes"]}
        for (left,right),alignments in pairs.items():
            state["pairs"].append([left,right])
            fd=out/"pairs"/(left+"__"+right+".filter.delta")
            with fd.open("w") as f:
                f.write("left.fa right.fa\nNUCMER\n")
                for r,q,a,b,c,d,errors,gaps in alignments:
                    # Supplied endpoints define aligned sequence lengths. This also permits a stale FASTA test.
                    f.write(f">{r} {q} {max(sizes[left].get(r,0),b)} {max(sizes[right].get(q,0),c,d)}\n")
                    f.write(f"{a} {b} {c} {d} {errors} {errors} 0\n")
                    for g in gaps: f.write(f"{g}\n")
                    f.write("0\n")
        args=SimpleNamespace(out=temp,tree_ref=ref,seed=seed,loci=n,locus_len=L,max_n_frac=frac,strict_loci=strict,locus_min_gap=gap)
        log=io.StringIO()
        with redirect_stderr(log):
            try:
                loci,names,R=mod.sample_loci(state,args,str(out/"phylo"))
            except SystemExit as e:
                if e.code!=1: raise
                return SimpleNamespace(failed=True,log=log.getvalue())
        result=out/"phylo"
        with (result/"loci.tsv").open() as f:
            rows=list(csv.DictReader(f,delimiter="\t"))
        seqs={lid:fasta(result/"loci"/(lid+".fa")) for lid in loci}
        by={(row["locus"],row["species"]):row for row in rows}
        return SimpleNamespace(failed=False,rows=rows,seqs=seqs,by=by,R=R,names=names,
                               loci=loci,log=log.getvalue())

# Non-first reference with both orders of pair, two reverse strands, FASTA descriptions and wrapped gzip.
s=dna(5000)
G={"Out.group":{"scaffold:7":rc(s)},"Ref_1":{"chr01.1":s.lower()},
   "Forward":{"x":s},"Inverted":{"x":rc(s)},"Neighbor":{"x":s}}
P={("Out.group","Ref_1"):[block("scaffold:7","chr01.1",1,len(s),len(s),1)]}
for label in ("Forward","Inverted","Neighbor"):
    c,d=(len(s),1) if label=="Inverted" else (1,len(s))
    P[("Ref_1",label)]=[block("chr01.1","x",1,len(s),c,d)]
def five(seed): return run(G,P,L=90,n=25,ref="Ref_1",seed=seed)
r=five(87)
starts=[]
correct=0
for lid in r.loci:
    a=int(r.by[lid,"Ref_1"]["start"])
    starts.append(a)
    for species in G:
        row=r.by[lid,species]
        est=(int(row["start"]),int(row["end"]),row["strand"],r.seqs[lid][species])
        coord=(len(s)-a-88,len(s)-a+1,"-") if species in ("Inverted","Out.group") else (a,a+89,"+")
        correct+=est==coord+(s[a-1:a+89],)
check("five_genome_mapping",r.R=="Ref_1" and correct==125 and all(set(x)==set(G) for x in r.seqs.values()),
      f"{correct}/125 rows agree with independent coordinates, strand and DNA")
check("nonoverlap",all(y-x>=90 for x,y in zip(sorted(starts),sorted(starts)[1:])), "25 reference windows")
same=five(87)
diff=five(88)
check("same_seed",same.rows==r.rows and same.seqs==r.seqs,"same seed, same TSV and DNA")
check("different_seed",diff.rows!=r.rows,"distinct seeds produce different windows")

# 40 reference bases, 1 deletion at position 11. The third genome forces a unique 20 bp window.
s=dna(40)
def deletion(k,rev=False,swapped=False,pos=11):
    t=s[:pos-1]+s[pos:]
    seq=rc(t) if rev else t
    C=block("chr1","chr1",k,k+19,k,k+19)
    if not swapped:
        B=block("chr1","chr1",1,40,39 if rev else 1,1 if rev else 39,1,[pos])
    else:
        B=block("chr1","chr1",1,39,40 if rev else 1,1 if rev else 40,1,[pos-41 if rev else -pos])
    p={("B","R") if swapped else ("R","B"):[B],("R","C"):[C]}
    v=run({"R":s,"B":seq,"C":s},p)
    item=v.by["locus_0001","B"]
    got=v.seqs["locus_0001"]["B"]
    wanted="".join(s[i-1] for i in range(k,k+20) if i!=pos)
    begin=seq.index(rc(wanted) if rev else wanted)+1
    end=begin+len(wanted)-1
    label="deletion_%s_%s_%s"%("left" if k==pos else "right" if k+19==pos else "internal","minus" if rev else "plus","swapped" if swapped else "normal")
    check(label,got==wanted and (int(item["start"]),int(item["end"]))==(begin,end),
          f"R {k}-{k+19}, gap at R {pos}, expected B {begin}-{end} ({wanted}), observed {item['start']}-{item['end']} ({got})")
for start,position in ((1,11),(11,11),(11,30)):
    for rev in (False,True):
        for swap in (False,True): deletion(start,rev,swap,position)
# B has an insertion after aligned base 10. Preserve all inserted bases between endpoints.
def insertion(rev):
    t=s[:10]+"AGC"+s[10:]
    out=run({"R":s,"B":rc(t) if rev else t,"C":s},
            {("R","B"):[block("chr1","chr1",1,40,43 if rev else 1,1 if rev else 43,3,[-11,-1,-1])],
             ("R","C"):[block("chr1","chr1",1,20,1,20)]})
    got=out.seqs["locus_0001"]["B"]
    check("insertion_"+("minus" if rev else "plus"),got==t[:23],f"expected {t[:23]}, observed {got}")
insertion(False)
insertion(True)

s=dna(20)
g={"R":s,"B":s,"C":s}
p={("R","B"):[full(20)],("R","C"):[full(20)]}
for name,sub,msg in [
    ("missing_pair",{("R","B"):[full(20)]},"no alignment between"),
    ("empty_alignment",{("R","B"):[full(20)],("R","C"):[]},"no locus found"),
    ("split_alignment",{("R","B"):[full(20)],("R","C"):[full(10),block("chr1","chr1",11,20,11,20)]},"no locus found")]:
    rr=run(g,sub)
    check(name,rr.failed and msg in rr.log,rr.log.strip().splitlines()[-1])
for nn,accept in [("N",True),("NN",False),("RY",False)]:
    gp=dict(g,C=nn+s[len(nn):])
    pp={("R","B"):[full(20)],("R","C"):[block("chr1","chr1",1,20,1,20,len(nn))]}
    rr=run(gp,pp)
    check("max_n_frac_"+nn,rr.failed!=accept,"5% threshold, accepted="+str(not rr.failed))
for m in (9,10,40,41):
    delta=abs(m-20)
    seq=s[:4]+("G"*delta+s[4:] if m>20 else s[4+delta:])
    sign=1 if m<20 else -1
    assert len(seq)==m
    pp={("R","B"):[full(20)],("R","C"):[block("chr1","chr1",1,20,1,m,delta,[sign*5]+[sign]*(delta-1))]}
    rr=run(dict(g,C=seq),pp)
    check("length_ratio_"+str(m), (not rr.failed and rr.seqs["locus_0001"]["C"]==seq) if 10<=m<=40 else rr.failed,
          f"R length 20, C length {m}, accepted="+str(not rr.failed))
# Input integrity and copy ambiguity. Cases below deliberately include problematic input.
trunc=run(dict(g,C=s[:7]),p)
check("stale_truncated_FASTA",trunc.failed, "rejected" if trunc.failed else
      "TSV length="+trunc.by["locus_0001","C"]["length"]+", actual FASTA length="+str(len(trunc.seqs["locus_0001"]["C"])))
dup=run(dict(g,C=[("chr1",s),("chr1","A"*20)]),p)
check("duplicate_FASTA_ID",dup.failed,"rejected" if dup.failed else f"expected fail-fast, got {dup.seqs['locus_0001']['C']}", "LIMIT")
def duplicate(order,err=0):
    recs={"q1":s,"q2":s if not err else "T"*err+s[err:]}
    return run(dict(g,C=recs),{("R","B"):[full(20)],("R","C"):[
        block("chr1",key,1,20,1,20,0 if key=="q1" else err) for key in order]})
q1=duplicate(["q1","q2"])
q2=duplicate(["q2","q1"])
sel=lambda v: "rejected" if v.failed else v.by["locus_0001","C"]["sequence"]
check("equal_duplicates",q1.failed and q2.failed,f"two tied full copies, flipped delta input order selects {sel(q1)} then {sel(q2)}","LIMIT")
check("unequal_duplicates",duplicate(["q1","q2"],3).failed,"reject both copies even if identity differs")
# Query reuse despite disjoint reference windows.
gs={"R":{"r1":s,"r2":s},"B":s,"C":{"c1":s,"c2":s}}
ps={("R","B"):[full(20,"r1"),full(20,"r2")],("R","C"):[full(20,"r1","c1"),full(20,"r2","c2")]}
rr=run(gs,ps,n=2)
check("reused_query_interval",len(rr.loci)==1,"two disjoint reference contigs share B chr1:1-20, returned "+str(len(rr.loci))+" loci","LIMIT")
seqs={"r"+str(i):s for i in range(100)}
queries={k:(s if i>=90 else "NN"+s[2:]) for i,k in enumerate(seqs)}
p100={("R","B"):[full(20,k,k) for k in seqs],("R","C"):[
        block(k,k,1,20,1,20,2 if i<90 else 0) for i,k in enumerate(seqs)]}
miss=[]
for seed in range(1,21):
    r=run({"R":seqs,"B":seqs,"C":queries},p100,seed=seed)
    if r.failed: miss.append(seed)
check("N_filter_candidate_budget",not miss,f"10 valid contigs of 100, requested 1. Out of 20 seeds, no locus for {miss}","LIMIT")
# Strict mode rejects all competing placements, even with unequal scores.
repeated=dict(g,C={"q1":s,"q2":"T"*2+s[2:]})
competing={("R","B"):[full(20)], ("R","C"):[
    block("chr1","q1",1,20,1,20),block("chr1","q2",1,20,1,20,2)]}
check("strict_competing",run(repeated,competing,strict=True).failed,
      "a lower-ranked full hit still makes the locus ambiguous")
check("strict_single",not run(g,p,strict=True).failed,"single full hits accepted")
for pos in (1,10,20):
    deletion_pairs={("R","B"):[full(20)], ("R","C"):[block("chr1","chr1",1,20,1,19,1,[pos])]}
    d=run(dict(g,C=s[:pos-1]+s[pos:]),deletion_pairs,strict=True)
    check("strict_deletion_%d"%pos,d.failed==(pos in (1,20)),"only deletions at window endpoints rejected")

def spacing(ref_gap,query_gap,required):
    t={"R":dna(40+ref_gap),"B":dna(40+query_gap),"C":dna(40+ref_gap)}
    u={("R",label):[full(20),block("chr1","chr1",21+ref_gap,40+ref_gap,21+gap,40+gap)]
       for label,gap in [('B',query_gap),('C',ref_gap)]}
    return len(run(t,u,n=2,gap=required).loci)
for left,right,required,num in [(10,9,9,2),(10,9,10,1),(9,10,10,1),(0,0,0,2),(0,0,1,1)]:
    obs=spacing(left,right,required)
    check("gap_%d_%d_min_%d"%(left,right,required),obs==num,
          "expected %d loci after all-genome spacing filter, observed %d"%(num,obs))
for label,kwargs in [('min_gap',{'gap':-1}),('n_frac',{'frac':1.1}),('length',{'L':0})]:
    check("invalid_"+label,run(g,p,**kwargs).failed,"invalid setting rejected")

# Position-level oracle. Generate paired columns independently from gapped
# edit paths and check strict and permissive clipping in both directions.
rng=random.Random(107)
mapped=0
for reverse in (False,True):
    for rep in range(50):
        ops=rng.choices("MDI",weights=[6,2,2],k=50)
        ref,query=51,500
        delta=[]
        columns=[]
        nmatch=0
        step=-1 if reverse else 1
        for op in ops:
            if op=="M":
                columns.append((ref,query))
                nmatch+=1
            else:
                delta.append((nmatch+1)*(1 if op=="D" else -1))
                nmatch=0
            ref+=int(op!="I")
            query+=step*int(op!="D")
        x=mod.DeltaAln("R","Q",51,ref-1,500,query-step,len(delta),delta)
        for from_ref in (False,True):
            hits=mod.CoverIndex([x],from_ref)
            low,high=(51,ref-1) if from_ref else sorted([500,query-step])
            pairs=dict(columns if from_ref else [(b,a) for a,b in columns])
            for test in range(30):
                lo,hi=sorted([rng.randint(low,high),rng.randint(low,high)])
                both=[q for r,q in pairs.items() if lo<=r<=hi]
                for strict in (False,True):
                    want=None
                    if both and (not strict or (lo in pairs and hi in pairs)):
                        want=("Q" if from_ref else "R",min(both),max(both),"-" if reverse else "+")
                    got=hits.map("R" if from_ref else "Q",lo,hi,strict)
                    assert (got[:4] if got else None)==want,(ops,lo,hi,from_ref,reverse,strict,got,want)
                    mapped+=1
check("randomized_indels",mapped==12000,"%d projections matched explicit alignment columns"%mapped)
report={"program_sha256":hashlib.sha256(program.read_bytes()).hexdigest(),"python":sys.version,
        "counts":{status:sum(v["status"]==status for v in checks) for status in ("PASS","FAIL","LIMIT")},"checks":checks}
print(report["counts"])
if any(v["status"]!="PASS" for v in checks):
    sys.exit(1)
