seed = 362617
seqfile = ../loci.phy
Imapfile = ../imap.txt
jobname = out
speciesdelimitation = 0
speciestree = 1 0.4 0.2 0.1
species&tree = 12 Hsap Cimi Sbol Cjac Anan Afus Pcup Lros Soed Apal Ccal Ahyb
               1 1 1 1 1 1 1 1 1 1 1 1
               ((((((Cimi,Sbol),Anan),((Cjac,Lros),Soed)),((Afus,Ahyb),Apal)),(Ccal,Pcup)),Hsap);
usedata = 1
nloci = 144
cleandata = 0
thetaprior = invgamma 3 0.006 e
tauprior = invgamma 3 0.08
locusrate = 1 0 0 5 iid
finetune = 1
print = 1 0 0 0
burnin = 10000
sampfreq = 2
nsample = 32000
threads = 1
