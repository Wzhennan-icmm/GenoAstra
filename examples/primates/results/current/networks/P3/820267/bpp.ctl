seed = 820267
seqfile = ../loci.phy
Imapfile = ../imap.txt
jobname = out
speciesdelimitation = 0
speciestree = 0
species&tree = 6 Panu Pham Pkin Pcyn Purs Late
               1 1 1 1 1 1
               ((Panu,(Pham,((Pkin,H[&tau-parent=yes]),(Pcyn,(Purs)H[&phi=0.2,&tau-parent=no])))),Late);
usedata = 1
nloci = 100
cleandata = 0
thetaprior = invgamma 3 0.004 e
tauprior = invgamma 3 0.02
phiprior = 1 1
locusrate = 1 0 0 5 iid
finetune = 1
print = 1 0 0 0
burnin = 4000
sampfreq = 2
nsample = 20000
threads = 1
