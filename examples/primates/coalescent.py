#!/usr/bin/env python3
"""Primate MSC fits from projected anchors. Run in the GenoAstra source root.

The two BPP A01 chains always remain separate. A00 conditions on the original
gibbon topology and does not validate it. No time calibration or migration fit.
"""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from statistics import mean
import csv, hashlib, json, re, shutil, subprocess, sys, time

PARAMS = {
    "gibbon": ("Hsap Nleu Hmol Ssyn Hleu Hpil Hagi Nsik Hklo Hmue Ngab Ncon", 500, .004, .04, 5000, 54321),
    "papionini": ("Mmul Panu Mleu Caty Msph Late Pham Pcyn Pkin Purs Ctor", 100, .004, .03, 4000, 54321),
    "platyrrhini": ("Hsap Cimi Sbol Cjac Anan Afus Pcup Lros Soed Apal Ccal Ahyb", 78, .006, .08, 4000, 54321),
    "strepsirrhini": ("Ogar Pcoq Psim Mmur Dmad Lcat Cmed Alan Eruf Vrub Cmaj", 42, .010, .12, 4000, 54321),
    "backbone": ("Hsap Nleu Mmul Rrox Cjac Cimi Csyr Mmur Ogar", 31, .004, .06, 4000, 12345),
}
GIBBON = ["((((Nleu,Nsik),(Ncon,Ngab)),((Hleu,Ssyn),(Hpil,((Hmol,Hklo),(Hagi,Hmue))))),Hsap);",
          "(((Hpil,((Hmol,Hagi),(Hklo,Hmue))),((Hleu,Ssyn),(Ncon,(Ngab,(Nleu,Nsik))))),Hsap);",
          "((((((Hagi,Hmue),(Hklo,Hmol)),Hpil),(Hleu,Ssyn)),((Ncon,(Nleu,Nsik)),Ngab)),Hsap);"]


def table(name, fields, rows):
    with open(args.out / (name + ".tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(fields.split())
        w.writerows(rows)


def summary(**fields):
    result.update(fields)
    (args.out / "summary.json").write_text(json.dumps(result, indent=2) + "\n")
    table("summary", " ".join(result), [list(result.values())])
    print(json.dumps(result), flush=True)


def input_data():
    db = {}
    for x in tips:
        files = sorted(args.data.rglob(x + ".fa"))
        if not files or len(files) > 1 and len({hashlib.sha256(f.read_bytes()).digest() for f in files}) > 1:
            raise ValueError("Missing or conflicting input: " + x)
        rows = ga.read_fasta_str(files[0])
        if len(dict(rows)) != len(rows) or any(len(s) != 900 for _, s in rows):
            raise ValueError("Invalid projected sequences: " + x)
        db[x] = {k: seq.upper() for k, seq in rows}
    common = set.intersection(*(set(db[x]) for x in tips))
    scores = []
    for k in common:
        if not re.fullmatch(r"chr([1-9]|1[0-9]|2[0-2])_[1-9]\d*", k):
            raise ValueError("Not an autosomal anchor: " + k)
        bad = {m.start() for t in tips for m in re.finditer(r"[^ACGT]", db[t][k])}
        if 900 - len(bad) >= 250:
            scores.append((len(bad), k, bad))
    selected, positions = [], defaultdict(list)
    with open(args.out / "loci.phy", "w") as f:
        for gaps, k, bad in sorted(scores):
            c, start = k.split("_")
            start = int(start)
            if any(abs(start - old) < 2800000 for old in positions[c]):
                continue
            positions[c].append(start)
            selected.append((k, c, start + 1050, start + 1949, 900 - gaps))
            print(len(tips), 900 - gaps, file=f)
            for t in tips:
                print(t + "^" + t, "".join(b for i,b in enumerate(db[t][k]) if i not in bad), file=f)
            print(file=f)
            if len(selected) == (args.limit or target):
                break
    table("loci", "anchor chr center_start1 center_end1 clean_bp", selected)
    (args.out / "imap.txt").write_text("".join(f"{x} {x}\n" for x in tips))
    result.update(common=len(common), passing=len(scores), loci=len(selected),
                  bp=sum(x[-1] for x in selected), chromosomes=len(positions))


def ladder(xs):
    z = xs[0]
    for x in xs[1:]:
        z = f"({z},{x})"
    return z + ";"


def run(i):
    fixed = i == 2
    wd = args.out / ["A01_1", "A01_2", "A00"][i]
    wd.mkdir()
    start = starts[i]
    assert sorted(ga.tree_leaves(ga.parse_newick(start))) == sorted(tips)
    burn = args.burnin if args.burnin is not None else (2000 if fixed else burnin)
    draws = min(10000, args.samples) if fixed else args.samples
    control = f"""seed = {[seed,98765,20261][i]}
seqfile = ../loci.phy
Imapfile = ../imap.txt
jobname = out
speciesdelimitation = 0
speciestree = {"0" if fixed else "1 0.4 0.2 0.1"}
species&tree = {len(tips)} {' '.join(tips)}
               {' '.join(['1']*len(tips))}
               {start}
usedata = 1
nloci = {result['loci']}
cleandata = 0
thetaprior = invgamma 3 {theta} e
tauprior = invgamma 3 {tau}
locusrate = 1 0 0 5 iid
finetune = 1
print = 1 0 0 0
burnin = {burn}
sampfreq = 2
nsample = {draws}
threads = 1
"""
    (wd / "bpp.ctl").write_text(control)
    if args.prepare:
        return "prepared"
    t0 = time.monotonic()
    with open(wd / "bpp.log", "w") as log:
        try:
            subprocess.run([exe,"--cfile","bpp.ctl"],cwd=wd,stdout=log,stderr=subprocess.STDOUT,
                           timeout=args.timeout,check=True)
        except subprocess.TimeoutExpired:
            return "timeout"
        except subprocess.CalledProcessError:
            print(wd.name, (wd / "bpp.log").read_text(errors="replace")[-700:],flush=True)
            return "failed"
    print(wd.name, round(time.monotonic()-t0,2), "s",flush=True)
    return "ok"


def trace(i):
    wd = args.out / f"A01_{i}"
    chain = []
    with open(wd / "out.mcmc.txt") as f:
        for line in f:
            if not line.strip():
                continue
            root = ga.parse_newick(re.sub(r"\s*#[0-9.eE+-]+","",line))
            assert sorted(ga.tree_leaves(root)) == sorted(tips)
            chain.append(ga.canon_rooted(root) + ";")
    assert len(chain) in [args.samples, args.samples+1]
    assert sum(n for n,p,t in ga.parse_bpp_a01(wd / "out.txt")["trees"]) == len(chain)
    # BPP 4.8.7 method.c mcmc_printinitial writes the starting tree BEFORE burn-in.
    # Validate against the untrimmed BPP report, then retain posterior draws only.
    extra = len(chain) - args.samples
    if extra:
        expected = ga.canon_rooted(ga.parse_newick(starts[i-1])) + ";"
        if chain[0] != expected:
            raise ValueError(f"Unexpected first A01 record: {chain[0]} vs {expected}")
        chain = chain[1:]
    result[f"initial_records_removed_{i}"] = extra
    counts = Counter(chain)
    with open(wd/"draws.nwk","w") as out:
        out.writelines(x+"\n" for x in chain)
    table(f"topologies_{i}", "n frequency rooted_newick",
          [(n,n/len(chain),s) for s,n in counts.most_common()])
    best, n = counts.most_common(1)[0]
    (wd / "map.nwk").write_text(best + "\n")
    result[f"trees{i}"] = len(chain)
    result[f"MAP{i}_freq"] = n/len(chain)
    result[f"MAP{i}"] = best
    return chain


def compare():
    chains = [trace(1),trace(2)]
    top = set(chains[0]) | set(chains[1])
    clades = {s: ga.rooted_clades(ga.parse_newick(s)) for s in top}
    allsets = set().union(*clades.values())
    frequent = []
    def stats(chain, key):
        flags = [int(key in clades[s]) for s in chain]
        pp = mean(flags)
        mid = len(flags)//2
        return pp, mean(flags[:mid]), mean(flags[mid:]), round(ga.ess(flags),2)
    count = [Counter(c) for c in chains]
    totals = [Counter() for _ in chains]
    for c, agg in zip(count, totals):
        for tree,n in c.items():
            for k in clades[tree]:
                agg[k] += n
    rows = []
    for k in sorted(allsets,key=lambda k: (len(k),sorted(k))):
        p,q = [agg[k]/len(c) for agg,c in zip(totals,chains)]
        d = abs(p-q)
        if max(p,q) >= .05:
            frequent.append(d)
            a,b = (stats(c,k) for c in chains)
        else:
            a,b = (p,"NA","NA","NA"),(q,"NA","NA","NA")
        rows.append([",".join(sorted(k)),*a,*b,d])
    table("clades","clade PP1 first1 second1 ESS1 PP2 first2 second2 ESS2 abs_delta",rows)
    a,b = result["MAP1"],result["MAP2"]
    result.update(rooted_RF=len(clades[a]^clades[b]),
                  unrooted_RF=len(ga.tree_splits(a)[0]^ga.tree_splits(b)[0]),
                  max_PP_difference=max(frequent,default=None),
                  topology_TV=0.5*sum(abs(count[0][s]/len(chains[0])-count[1][s]/len(chains[1])) for s in top))
    if args.group=="gibbon":
        for i,t in enumerate([a,b],1):
            result[f"rooted_RF{i}_historical"]=len(clades[t]^ga.rooted_clades(ga.parse_newick(GIBBON[2])))


def parameters():
    path = args.out / "A00" / "out.mcmc.txt"
    root = ga.parse_newick(GIBBON[2])
    clades = [frozenset(ga.tree_leaves(n)) for n in ga.tree_nodes(root)]
    samples = ga.bpp_a00_samples(str(path),clades,{x:x for x in tips},min(args.samples,10000))
    table("fixed_parameters","parameter clade mean HPD_low HPD_high ESS",
          [[kind,",".join(sorted(group)),mean(v),*ga.hpd95(v),round(ga.ess(v),2)]
           for (kind,group),v in samples.items()])
    result["root_tau"] = mean(samples["tau",frozenset(tips)])


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--ga",type=Path,default=Path("scripts"))
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--data",type=Path,required=True)
    p.add_argument("--group",choices=PARAMS,required=True)
    p.add_argument("--bpp",default="bpp")
    p.add_argument("--timeout",type=int,default=490)
    p.add_argument("--samples",type=int,default=20000)
    p.add_argument("--burnin",type=int)
    p.add_argument("--limit",type=int)
    p.add_argument("--rescore",action="store_true",help="Recompute summaries from existing successful trace files")
    p.add_argument("--prepare",action="store_true")
    args=p.parse_args()
    sys.path.insert(0,str(args.ga.resolve()))
    import mumsyn as ga
    if args.rescore:
        result = json.loads((args.out/"summary.json").read_text())
        names,target,theta,tau,burnin,seed=PARAMS[args.group]
        tips=names.split()
        order=tips if args.group=="backbone" else tips[1:]+tips[:1]
        starts=GIBBON if args.group=="gibbon" else [ladder(order),ladder(order[-2::-1]+order[-1:])]
        assert result["group"] == args.group and result["status"] == "completed"
        args.samples=result["requested_draws"]
        compare()
        summary()
        sys.exit(0)
    if args.out.exists() and any(args.out.iterdir()):
        p.error("Use an empty output directory")
    args.out.mkdir(exist_ok=True,parents=True)
    exe = shutil.which(args.bpp)
    if not args.prepare:
        if not exe:
            p.error("BPP not found")
        exe = str(Path(exe).resolve())
    names,target,theta,tau,burnin,seed=PARAMS[args.group]
    tips=names.split()
    order=tips if args.group=="backbone" else tips[1:]+tips[:1]
    starts=GIBBON if args.group=="gibbon" else [ladder(order),ladder(order[-2::-1]+order[-1:])]
    result=dict(group=args.group, target_loci=target, BPP=ga.bpp_version(exe)[1] if not args.prepare else "NA",
                requested_draws=args.samples,
                short_chain=(args.samples<20000 or args.burnin is not None and args.burnin<burnin))
    try:
        input_data()
    except ValueError as e:
        summary(status="missing_or_invalid_input",reason=str(e))
        sys.exit(1)
    if result["loci"]<2:
        summary(status="too_few_loci")
        sys.exit(1)
    summary(status="prepared")
    with ThreadPoolExecutor(max_workers=len(starts)) as pool:
        status=list(pool.map(run,range(len(starts))))
    result.update(chain1=status[0],chain2=status[1],fixed=status[2] if len(status)>2 else "not_requested")
    if args.prepare:
        sys.exit(0)
    if status[:2]==["ok","ok"]:
        compare()
    summary(status="A01_complete" if status[:2]==["ok","ok"] else "incomplete")
    if result["fixed"]=="ok":
        parameters()
    summary(status="completed" if set(status)=={"ok"} else "incomplete")
    if set(status)!={"ok"}:
        sys.exit(1)
