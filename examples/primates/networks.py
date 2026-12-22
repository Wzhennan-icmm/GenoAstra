#!/usr/bin/env python3
"""Two independent BPP MSci fits per fixed Appendix 6.3 network.

Column names and values describe the recorded BPP phi parameter. Never infer
the donor from a job name or interpret empty boundary bins as infinite evidence.
Run from the GenoAstra repository root, after coalescent.py produced loci.phy.
"""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import statistics
import subprocess
import sys

MODELS = {
    "N1": ("gibbon", "Nleu Nsik Ncon Ngab Hleu",
           "(((Ncon,((Nleu,Nsik))H[&phi=0.2,&tau-parent=no]),(Ngab,H[&tau-parent=yes])),Hleu);"),
    "C2": ("platyrrhini", "Cjac Lros Soed Cimi",
           "(((Cjac,(Lros)H[&phi=0.2,&tau-parent=no]),(Soed,H[&tau-parent=yes])),Cimi);"),
    "P1": ("papionini", "Panu Pham Pkin Pcyn Purs Late",
           "(((Panu,H[&tau-parent=yes]),((Pham)H[&phi=0.2,&tau-parent=no],(Pkin,(Pcyn,Purs)))),Late);"),
    "P3": ("papionini", "Panu Pham Pkin Pcyn Purs Late",
           "((Panu,(Pham,((Pkin,H[&tau-parent=yes]),(Pcyn,(Purs)H[&phi=0.2,&tau-parent=no])))),Late);"),
}


def subset(path, wd, species):
    it = iter(line.strip() for line in path.read_text().splitlines() if line.strip())
    n = bp = 0
    with open(wd / "loci.phy", "w") as out:
        for header in it:
            size, length = map(int,header.split())
            seqs = {}
            for _ in range(size):
                name, seq = next(it).split()
                key = name.split("^")[-1]
                if key in seqs or len(seq)!=length or set(seq)-set("ACGT"):
                    raise ValueError(f"Invalid locus {n+1} in {path}")
                seqs[key] = seq
            print(len(species),length,file=out)
            for x in species:
                print(x+"^"+x,seqs[x],file=out)
            print(file=out)
            n += 1
            bp += length
    (wd / "imap.txt").write_text("".join(f"{x} {x}\n" for x in species))
    if n < 2:
        raise ValueError("Too few loci")
    return n,bp


def run(job):
    name,seed,n,bp = job
    _,tips,network = MODELS[name]
    wd = args.out/name/str(seed)
    wd.mkdir()
    full = 12000 if name=="N1" else 20000
    nominal_burn = 3000 if name=="N1" else 4000
    draws = args.n1_samples if name=="N1" else args.samples
    burn = args.burnin if args.burnin is not None else nominal_burn
    control = f"""seed = {seed}
seqfile = ../loci.phy
Imapfile = ../imap.txt
jobname = out
speciesdelimitation = 0
speciestree = 0
species&tree = {len(tips.split())} {tips}
               {' '.join('1' for _ in tips.split())}
               {network}
usedata = 1
nloci = {n}
cleandata = 0
thetaprior = invgamma 3 {0.008 if name=='C2' else 0.004} e
tauprior = invgamma 3 {0.04 if name=='C2' else 0.02}
phiprior = 1 1
locusrate = 1 0 0 5 iid
finetune = 1
print = 1 0 0 0
burnin = {burn}
sampfreq = 2
nsample = {draws}
threads = 1
"""
    (wd/"bpp.ctl").write_text(control)
    row = dict(model=name, seed=seed, loci=n, bp=bp, burnin=burn, requested=draws,
               short_chain=int(draws<full or burn<nominal_burn))
    if args.prepare:
        return dict(row,status="prepared")
    try:
        with open(wd/"bpp.log","w") as log:
            subprocess.run([exe,"--cfile","bpp.ctl"],stdout=log,stderr=subprocess.STDOUT,
                           check=True,cwd=wd,timeout=args.timeout)
        headers, cols = ga.read_mcmc(wd/"out.mcmc.txt")
        matches = [j for j,key in enumerate(headers) if key.lower().startswith("phi")]
        if len(matches)!=1:
            raise ValueError("Expected one phi column, found "+str(headers))
        j = matches[0]
        x = cols[j]
        if len(x)!=draws or not all(0<=v<=1 for v in x):
            raise ValueError(f"Invalid phi values or sample count {len(x)}")
        lo,hi = ga.hpd95(x)
        row.update(status="ok",phi_header=headers[j],draws=len(x),phi_mean=statistics.mean(x),
                   HPD_low=lo,HPD_high=hi,ESS_batch=round(ga.ess(x),2),
                   n_lt_002=sum(v<.02 for v in x),n_gt_098=sum(v>.98 for v in x),
                   first_half=statistics.mean(x[:draws//2]),second_half=statistics.mean(x[draws//2:]))
    except (subprocess.SubprocessError,OSError,ValueError,SystemExit) as err:
        row.update(status="failed")
        print(name,seed,err,(wd/"bpp.log").read_text(errors="replace")[-500:],flush=True)
    return row


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--ga",type=Path,default=Path("scripts"))
    p.add_argument("--bpp",default="bpp")
    p.add_argument("--n1-samples",type=int,default=4000)
    p.add_argument("--samples",type=int,default=20000)
    p.add_argument("--burnin",type=int)
    p.add_argument("--timeout",type=int,default=750)
    p.add_argument("--prepare",action="store_true")
    args=p.parse_args()
    if min(args.n1_samples,args.samples)<2:
        p.error("Need at least two samples")
    sys.path.insert(0,str(args.ga.resolve()))
    import mumsyn as ga
    exe = shutil.which(args.bpp)
    if not args.prepare:
        if not exe:
            p.error("Cannot locate BPP executable")
        exe = str(Path(exe).resolve())
    if args.out.exists() and any(args.out.iterdir()):
        p.error("Use an empty output directory")
    args.out.mkdir(parents=True,exist_ok=True)
    if not args.prepare:
        (args.out/"version.txt").write_text(ga.bpp_version(exe)[1]+"\n")
    jobs,rows=[],[]
    for name,(group,tips,net) in MODELS.items():
        wd = args.out/name
        wd.mkdir()
        try:
            n,bp=subset(args.data/group/"loci.phy",wd,tips.split())
            jobs.extend((name,seed,n,bp) for seed in (20267,820267))
        except (OSError,KeyError,StopIteration,ValueError) as exc:
            print(group,exc,flush=True)
            rows.append(dict(model=name,status="bad_input"))
    with ThreadPoolExecutor(max_workers=4) as pool:
        rows.extend(pool.map(run,jobs))
    columns=("model seed status loci bp burnin requested short_chain phi_header draws phi_mean "
             "HPD_low HPD_high ESS_batch n_lt_002 n_gt_098 first_half second_half abs_chain_delta").split()
    with open(args.out/"summary.tsv","w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=columns,delimiter="\t",restval="NA",lineterminator="\n")
        w.writeheader()
        for row in rows:
            values=[r["phi_mean"] for r in rows if r["model"]==row["model"] and r["status"]=="ok"]
            if len(values)==2:
                row["abs_chain_delta"]=abs(values[0]-values[1])
            w.writerow(row)
    print((args.out/"summary.tsv").read_text())
    if any(r["status"] not in ("ok","prepared") for r in rows):
        sys.exit(1)
