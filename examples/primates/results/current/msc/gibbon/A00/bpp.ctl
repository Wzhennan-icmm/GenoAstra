seed = 20261
seqfile = ../loci.phy
Imapfile = ../imap.txt
jobname = out
speciesdelimitation = 0
speciestree = 0
species&tree = 12 Hsap Nleu Hmol Ssyn Hleu Hpil Hagi Nsik Hklo Hmue Ngab Ncon
               1 1 1 1 1 1 1 1 1 1 1 1
               ((((((Hagi,Hmue),(Hklo,Hmol)),Hpil),(Hleu,Ssyn)),((Ncon,(Nleu,Nsik)),Ngab)),Hsap);
usedata = 1
nloci = 500
cleandata = 0
thetaprior = invgamma 3 0.004 e
tauprior = invgamma 3 0.04
locusrate = 1 0 0 5 iid
finetune = 1
print = 1 0 0 0
burnin = 2000
sampfreq = 2
nsample = 10000
threads = 1
