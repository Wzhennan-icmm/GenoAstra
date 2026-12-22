seed = 590641
seqfile = ../loci.phy
Imapfile = ../imap.txt
jobname = out
speciesdelimitation = 0
speciestree = 1 0.4 0.2 0.1
species&tree = 12 Hsap Nleu Hmol Ssyn Hleu Hpil Hagi Nsik Hklo Hmue Ngab Ncon
               1 1 1 1 1 1 1 1 1 1 1 1
               (((((Nleu,Nsik),Ncon),Ngab),((Hpil,((Hmol,Hklo),(Hagi,Hmue))),(Hleu,Ssyn))),Hsap);
usedata = 1
nloci = 220
cleandata = 0
thetaprior = invgamma 3 0.004 e
tauprior = invgamma 3 0.04
locusrate = 1 0 0 5 iid
finetune = 1
print = 1 0 0 0
burnin = 10000
sampfreq = 2
nsample = 50000
threads = 1
