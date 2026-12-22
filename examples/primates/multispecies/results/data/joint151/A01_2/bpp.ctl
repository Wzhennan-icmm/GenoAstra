seed = 98765
seqfile = ../loci.phy
Imapfile = ../imap.txt
jobname = out
speciesdelimitation = 0
speciestree = 1 0.4 0.2 0.1
species&tree = 55 Hsap Ptro Ppan Ggor Pabe Hagi Hmue Hklo Hmol Hpil Hleu Ssyn Nleu Nsik Ncon Ngab Mmul Mfas Mnem Caty Ctor Mleu Msph Late Panu Pham Pkin Pcyn Purs Csab Rrox Rbie Afus Ahyb Apal Ccal Pcup Anan Cimi Sbol Cjac Lros Soed Csyr Alan Pcoq Cmaj Cmed Mmur Lcat Psim Eruf Vrub Dmad Ogar
               1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1
               ((((((((Hsap,(Ptro,Ppan)),Ggor),Pabe),(((((Hagi,Hmue),(Hklo,Hmol)),Hpil),(Hleu,Ssyn)),(((Nleu,Nsik),Ngab),Ncon))),(((((Mmul,Mfas),Mnem),(((Caty,Ctor),(Mleu,Msph)),(Late,((Panu,Pham),((Pkin,Purs),Pcyn))))),Csab),(Rrox,Rbie))),((((Afus,Ahyb),Apal),((Anan,(Cimi,Sbol)),((Cjac,Lros),Soed))),(Ccal,Pcup))),Csyr),(((((Alan,Pcoq),((Cmaj,Cmed),Mmur)),(((Lcat,Psim),Eruf),Vrub)),Dmad),Ogar));
usedata = 1
nloci = 151
cleandata = 0
thetaprior = invgamma 3 0.004 e
tauprior = invgamma 3 0.06
locusrate = 1 0 0 5 iid
finetune = 1
print = 1 0 0 0
burnin = 2000
sampfreq = 2
nsample = 5000
threads = 3
