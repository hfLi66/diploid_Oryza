          seed = -9033333

       seqfile = seqfile.phy
      treefile = treefile.tre
       outfile = mcmctree.out
      mcmcfile = mcmc.txt

         noisy = 3

       seqtype = 0
        ndata = 1
      usedata = 2 in.BV

        clock = 2
      RootAge = '<0.303'

        model = 7
        alpha = 0.5
        ncatG = 5
    cleandata = 0

      BDparas = 1 1 0
  kappa_gamma = 6 2
  alpha_gamma = 1 1
  rgene_gamma = 2 20
 sigma2_gamma = 1 10

      finetune = 1: .1 .1 .1 .1 .1 .1

        print = 1
       burnin = 10000000
     sampfreq = 10000
      nsample = 100000
