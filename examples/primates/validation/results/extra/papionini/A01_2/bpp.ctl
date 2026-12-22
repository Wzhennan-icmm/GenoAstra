seed = 590641
seqfile = ../loci.phy
Imapfile = ../imap.txt
jobname = out
speciesdelimitation = 0
speciestree = 1 0.4 0.2 0.1
species&tree = 11 Mmul Panu Mleu Caty Msph Late Pham Pcyn Pkin Purs Ctor
               1 1 1 1 1 1 1 1 1 1 1
               ((((((Pkin,Purs),Pcyn),(Panu,Pham)),Late),((Caty,Ctor),(Mleu,Msph))),Mmul);
usedata = 1
nloci = 160
cleandata = 0
thetaprior = invgamma 3 0.004 e
tauprior = invgamma 3 0.03
locusrate = 1 0 0 5 iid
finetune = 1
print = 1 0 0 0
burnin = 10000
sampfreq = 2
nsample = 50000
threads = 1
