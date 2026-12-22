seed = 820267
seqfile = ../loci.phy
Imapfile = ../imap.txt
jobname = out
speciesdelimitation = 0
speciestree = 0
species&tree = 4 Cjac Lros Soed Cimi
               1 1 1 1
               (((Cjac,(Lros)H[&phi=0.2,&tau-parent=no]),(Soed,H[&tau-parent=yes])),Cimi);
usedata = 1
nloci = 78
cleandata = 0
thetaprior = invgamma 3 0.008 e
tauprior = invgamma 3 0.04
phiprior = 1 1
locusrate = 1 0 0 5 iid
finetune = 1
print = 1 0 0 0
burnin = 4000
sampfreq = 2
nsample = 20000
threads = 1
