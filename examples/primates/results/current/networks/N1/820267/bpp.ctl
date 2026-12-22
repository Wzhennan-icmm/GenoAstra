seed = 820267
seqfile = ../loci.phy
Imapfile = ../imap.txt
jobname = out
speciesdelimitation = 0
speciestree = 0
species&tree = 5 Nleu Nsik Ncon Ngab Hleu
               1 1 1 1 1
               (((Ncon,((Nleu,Nsik))H[&phi=0.2,&tau-parent=no]),(Ngab,H[&tau-parent=yes])),Hleu);
usedata = 1
nloci = 500
cleandata = 0
thetaprior = invgamma 3 0.004 e
tauprior = invgamma 3 0.02
phiprior = 1 1
locusrate = 1 0 0 5 iid
finetune = 1
print = 1 0 0 0
burnin = 3000
sampfreq = 2
nsample = 12000
threads = 1
