seed = 54321
seqfile = ../loci.phy
Imapfile = ../imap.txt
jobname = out
speciesdelimitation = 0
speciestree = 1 0.4 0.2 0.1
species&tree = 11 Ogar Pcoq Psim Mmur Dmad Lcat Cmed Alan Eruf Vrub Cmaj
               1 1 1 1 1 1 1 1 1 1 1
               ((((((((((Pcoq,Psim),Mmur),Dmad),Lcat),Cmed),Alan),Eruf),Vrub),Cmaj),Ogar);
usedata = 1
nloci = 42
cleandata = 0
thetaprior = invgamma 3 0.01 e
tauprior = invgamma 3 0.12
locusrate = 1 0 0 5 iid
finetune = 1
print = 1 0 0 0
burnin = 4000
sampfreq = 2
nsample = 20000
threads = 1
