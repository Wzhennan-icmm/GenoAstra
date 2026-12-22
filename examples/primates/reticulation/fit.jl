using PhyloNetworks, SNaQ, CSV, DataFrames
function fitjob(src, dst, nruns, seed)
    mkpath(dst)
    net=readnewick(read(joinpath(src,"start.nwk"),String))
    d=readtableCF(joinpath(src,"CF.csv"))
    out=strip(read(joinpath(src,"root.txt"),String))
    open(joinpath(dst,"models.tsv"),"w") do io
        println(io,"hmax\thybrids\tseed\truns\tfscore\troot_ok\tnetwork")
        for h in 0:2
            prefix=joinpath(dst,"h$h")
            s=seed+h
            net=snaq!(deepcopy(net),deepcopy(d); hmax=h,seed=s,runs=nruns,Nfail=55,filename=prefix)
            x=deepcopy(net)
            ok=true
            try
                rootatnode!(x,out)
            catch
                ok=false
                x=deepcopy(net)
            end
            directedges!(x)
            CSV.write(prefix*".edges.csv",DataFrame([(edge=e.number,parent=getparent(e).number,child=getchild(e).number,label=getchild(e).name,gamma=e.gamma,hybrid=e.hybrid,major=e.ismajor,len=e.length) for e in x.edge]))
            v=deepcopy(d)
            SNaQ.topologyQpseudolik!(deepcopy(net),v)
            df=SNaQ.fittedquartetCF(v,:wide)
            @assert ncol(df)==10
            CSV.write(prefix*".pred.csv",df)
            line=join([h,length(net.hybrid),s,nruns,net.fscore,ok,writenewick(x)],"\t")
            println(io,line)
            println("MODEL ",dst," ",line)
            flush(io)
        end
    end
end
function main()
    src,dst=ARGS[1:2]
    for line in readlines(joinpath(src,ARGS[3]*".jobs"))
        tag,nruns,seed=split(line)
        fitjob(joinpath(src,tag),joinpath(dst,tag),parse(Int,nruns),parse(Int,seed))
    end
end
main()
