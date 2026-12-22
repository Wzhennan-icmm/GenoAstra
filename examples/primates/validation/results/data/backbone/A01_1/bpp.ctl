seed = 12345
seqfile = ../loci.phy
Imapfile = ../imap.txt
jobname = out
speciesdelimitation = 0
speciestree = 1 0.4 0.2 0.1
species&tree = 9 Hsap Nleu Mmul Rrox Cjac Cimi Csyr Mmur Ogar
               1 1 1 1 1 1 1 1 1
               ((((((((Hsap,Nleu),Mmul),Rrox),Cjac),Cimi),Csyr),Mmur),Ogar);
usedata = 1
nloci = 60
cleandata = 0
thetaprior = invgamma 3 0.004 e
tauprior = invgamma 3 0.06
locusrate = 1 0 0 5 iid
finetune = 1
print = 1 0 0 0
burnin = 4000
sampfreq = 2
nsample = 20000
threads = 1
