using PhyloNetworks, SNaQ, CSV, DataFrames
# Re-estimate on training CFs only when a saved network and its fixed evaluator disagree.
function main()
    count,fit,table=ARGS
    checks=CSV.read(table,DataFrame;delim='\t')
    for r in eachrow(checks)
        if abs(r.difference)>0.0001
            src=joinpath(count,r.group,r.panel,r.train)
            dst=joinpath(fit,r.group,r.panel,r.train)
            mp=joinpath(dst,"models.tsv")
            old=joinpath(dst,"original")
            mkpath(old)
            isfile(joinpath(old,"models.tsv")) || cp(mp,joinpath(old,"models.tsv"))
            m=CSV.read(mp,DataFrame;delim='\t')
            i=r.hmax+1
            prefix="h"*string(r.hmax)
            net=readnewick(String(m.network[i]))
            v=readtableCF(joinpath(src,"CF.csv"))
            println("ORIGINAL ",dst," ",prefix," ",r.reported," ",r.reevaluated," ",m.network[i])
            net=SNaQ.topologymaxQpseudolik!(net,v;verbose=false,ftolRel=1e-10,ftolAbs=1e-10,xtolRel=1e-8,xtolAbs=1e-9)
            df=SNaQ.fittedquartetCF(v,:wide)
            kl=sum(100*df[j,k]*log(df[j,k]/max(1e-12,df[j,k+3])) for k=5:7 for j=1:nrow(df) if df[j,k]>0)
            println("UPDATED ",dst," ",prefix," ",net.fscore," ",kl," ",writenewick(net))
            @assert abs(kl-net.fscore)<1e-4
            @assert length(net.hybrid)==m.hybrids[i]
            x=deepcopy(net)
            ok=true
            try
                rootatnode!(x,strip(read(joinpath(src,"root.txt"),String)))
            catch
                ok=false
                x=deepcopy(net)
            end
            directedges!(x)
            for ext in [".edges.csv",".pred.csv"]
                cp(joinpath(dst,prefix*ext),joinpath(old,prefix*ext))
            end
            CSV.write(joinpath(dst,prefix*".pred.csv"),df)
            CSV.write(joinpath(dst,prefix*".edges.csv"),DataFrame([(edge=e.number,parent=getparent(e).number,child=getchild(e).number,label=getchild(e).name,gamma=e.gamma,hybrid=e.hybrid,major=e.ismajor,len=e.length) for e in x.edge]))
            lines=readlines(mp)
            lines[i+1]=join([r.hmax,length(net.hybrid),m.seed[i],m.runs[i],net.fscore,ok,writenewick(x)],"\t")
            write(mp,join(lines,"\n")*"\n")
        end
    end
end
main()
