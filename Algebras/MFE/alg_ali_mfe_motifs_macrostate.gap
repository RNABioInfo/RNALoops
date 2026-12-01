/*
Known problems with algebra mfe for grammar MacroState:
1) Ambiguous dangling bases between two stems: This affects algebra functions ambd, ambd_Pr, mladr, mladlr, mldladr, mladldr and mladl, i.e. all functions combining two stem substructures with one base between them.
   Here is an example. We have some left stem and the given right stem. A single A base sits between both and might dangle to the left or right. Lets assume it will dangle to the right stem. (All energie values are made up to keep it simple)

    left-stem   right-stem
    xxzzzzzyy A GGGGAAACUCUC
    ((.....)) . (((.....))).    solution 1: -2.0 kcal/mol
    ((.....)) . (((......)))    solution 2: -1.9 kcal/mol

   With dynamic programming we would have first calculated the optimal result for left- and right-stem, before we put them all together. To keep the example small, let us further assume there are only two competing solutions for the right-stem subproblem, with energies:
    GGGGAAACUCUC
    (((.....))).    alternative 1   1.3 kcal/mol
    (((......)))    alternative 2   1.6 kcal/mol
   Thus we would discard alternative 2.
   Now, we also consider the dangling A base and the left-stem. Remember A should dangle to the right-stem, thus we don't care about the left-stem for this example. If A dangles on the basepair G-U it creates -0.3 kcal/mol stabilizing energy, if it dangles on G-C it creates -0.7 kcal. Best energy for left-stem is - say - -3.0 kcal/mol with structure ((.....)) Thus combining all energies is, we get solution 1:
   	   -3.0 kcal/mol for left stem
     + -0.3 kcal/mol for dangling
     +  1.3 kcal/mol for right stem
     = -2.0 kcal/mol with structure ((.....)).(((.....))).
   But if we had kept alternative 2 we would have -3.0 kcal/mol + -0.7 kcal/mol + 1.6 kcal/mol = -2.1 kcal/mol with structure ((.....)).(((......))) for the better solution 2.
   You see we violate Bellman's Principle of Optimallity at those algebra functions. Since dangling contributions have not too high values this effect is not often seen for real RNA inputs.

2) Dangling alternatives for one stem: This affects algebra functions edlr and mldlr, i.e. all functions where bases on both sides of a stem dangle to it.
   This effect can only be seen for Turner 2004 energy parameters.
   Here is a concrete example:
    UCCGGUGCGGG
    .(((...))).    true MFE: -2.00 kcal/mol
   The energy is a combination of -0.3 kcal/mol for the stacked hairpin loop plus -1.7 kcal/mol for the rightmost G dangling on the stack. The leftmost U a seen as an unpaired base.
   To resemble this optimal candidate with MacroState we would need something like cadd(sadd(U), edr(sr(C,hl(C,G,GUG,C,G),G)) but such a candidate cannot be constructured with MacroState.
   MacroStates candidate for the structure is cadd(edlr(U,sr(C,hl(C,G,GUG,C,G),G),G),nil())
   For edlr the energy tables of external mismatches is consulted in Turner2004 which are significant different from dl_dangle and dr_dangle. In Turner 1999 edlr is just the sum of dl_dangle and dr_dangle.
*/

algebra alg_ali_mfe implements sig_foldrna(alphabet = M_Char, answer = mfecovarmotif_macrostate) {
    mfecovarmotif_macrostate sadd(Subsequence lb,mfecovarmotif_macrostate e) {
    mfecovarmotif_macrostate res = e;

    int sbase_sum = 0;
    for (int k = 0; k < int(rows(lb)); k=k+1) {
      if (column(seq_char(lb,lb.i),k) != GAP_BASE) {
        sbase_sum = sbase_sum + sbase_energy();
      }
    }
    res.mfe = res.mfe + (sbase_sum / float(rows(lb)));
    res.firstStem.i = lb.i;
    res.firstStem.j = e.firstStem.j;
    res.motif = e.motif;
    return res;
  }

  mfecovarmotif_macrostate cadd(mfecovarmotif_macrostate le,mfecovarmotif_macrostate re) {
    return (le+re);
  }

  mfecovarmotif_macrostate cadd_Pr(mfecovarmotif_macrostate le,mfecovarmotif_macrostate re) {
    return (le+re);
  }

  mfecovarmotif_macrostate cadd_Pr_Pr(mfecovarmotif_macrostate le,mfecovarmotif_macrostate re) {
    return (le+re);
  }

  mfecovarmotif_macrostate cadd_Pr_Pr_Pr(mfecovarmotif_macrostate le,mfecovarmotif_macrostate re) {
    return (le+re);
  }

  mfecovarmotif_macrostate ambd(mfecovarmotif_macrostate le,Subsequence b,mfecovarmotif_macrostate re) {
    mfecovarmotif_macrostate res = le;

    Subsequence leftStem = restoreSeq(le.firstStem, b);
    Subsequence rightStem = restoreSeq(re.firstStem, b);

    res.mfe = le.mfe + re.mfe + (min(dr_energy(leftStem, leftStem), dl_energy(rightStem, rightStem)) / float(rows(b)));
    res.firstStem = le.firstStem;
    return res;
  }

  mfecovarmotif_macrostate ambd_Pr(mfecovarmotif_macrostate le,Subsequence b,mfecovarmotif_macrostate re) {
    mfecovarmotif_macrostate res = le;

    Subsequence leftStem = restoreSeq(le.firstStem, b);
    Subsequence rightStem = restoreSeq(re.firstStem, b);

    res.mfe = le.mfe + re.mfe + (min(dr_energy(leftStem, leftStem), dl_energy(rightStem, rightStem)) / float(rows(b)));
    res.firstStem = le.firstStem;
    return res;
  }

  mfecovarmotif_macrostate nil(Subsequence loc) {
    mfecovarmotif_macrostate res;
    res.mfe         = 0;
    res.covar       = 0;
    res.firstStem.i = loc.i;
    res.firstStem.j = loc.j;
    res.lastStem.i  = loc.i;
    res.lastStem.j  = loc.j;
    res.motif       = 0;
    return res;
  }

  mfecovarmotif_macrostate edl(Subsequence lb,mfecovarmotif_macrostate e, Subsequence rloc) {
    mfecovarmotif_macrostate res = e;
    Subsequence stem        = restoreSeq(e.firstStem, lb);
    res.mfe                 = e.mfe + ((dl_energy(stem, stem) + termau_energy(stem, stem)) / float(rows(lb)));
    res.firstStem           = e.firstStem;
    res.motif               = e.motif;
    return res;
  }

  mfecovarmotif_macrostate edr(Subsequence lloc, mfecovarmotif_macrostate e,Subsequence rb) {
    mfecovarmotif_macrostate res = e;
    Subsequence stem        = restoreSeq(e.firstStem, rb);
    res.mfe                 = e.mfe + ((dr_energy(stem, stem) + termau_energy(stem, stem)) / float(rows(rb)));
    res.firstStem           = e.firstStem;
    res.motif               = e.motif;
    return res;
  }

  mfecovarmotif_macrostate edlr(Subsequence lb,mfecovarmotif_macrostate e,Subsequence rb) {
    mfecovarmotif_macrostate res = e;
    Subsequence stem        = restoreSeq(e.firstStem, lb);
    res.mfe                 = e.mfe + ((ext_mismatch_energy(stem, stem) + termau_energy(stem, stem)) / float(rows(lb)));
    res.firstStem           = e.firstStem;
    res.motif               = e.motif;
    return res;
  }

  mfecovarmotif_macrostate drem(Subsequence lloc, mfecovarmotif_macrostate e, Subsequence rloc) {
    mfecovarmotif_macrostate res = e;
    Subsequence stem             = restoreSeq(e.firstStem, lloc);
    res.mfe                      = e.mfe + (termau_energy(stem, stem) / float(rows(lloc)));
    res.motif                    = e.motif;
    return res;
  }

  mfecovarmotif_macrostate dall(Subsequence lloc, mfecovarmotif_macrostate e, Subsequence rloc) {
    return e;
  }


  mfecovarmotif_macrostate sr(Subsequence lb,mfecovarmotif_macrostate e,Subsequence rb) {
    mfecovarmotif_macrostate res = e;
    res.firstStem.i              = lb.i;
    res.firstStem.j              = rb.j;
    Subsequence stem             = restoreSeq(res.firstStem, lb);
    res.mfe                      = e.mfe + (sr_energy(stem, stem) / float(rows(lb)));
    return res;
  }

  mfecovarmotif_macrostate hl(Subsequence lb,Subsequence region,Subsequence rb) {
    HairpinLoopMotif _;
    mfecovarmotif_macrostate res;
    res.firstStem.i = lb.i;
    res.firstStem.j = rb.j;
    res.mfe         = hl_energy(region) / float(rows(lb));
    res.covar       = covscore(lb, lb.i, rb.i);
    res.motif       = res.motif + motifscore(region,_);
    return res;
  }


  mfecovarmotif_macrostate bl(Subsequence lb,Subsequence lregion,mfecovarmotif_macrostate e,Subsequence rb) {
    BulgeLoopMotif _;
    mfecovarmotif_macrostate res = e;
    res.firstStem.i              = lb.i;
    res.firstStem.j              = rb.j;
    res.mfe                      = res.mfe + (bl_energy(lregion,rb) / float(rows(lb)));
    res.covar                    = res.covar + covscore(lb, lb.i, rb.i);
    res.motif                    = res.motif + motifscore(lregion,_); 
    return res;
  }

  mfecovarmotif_macrostate br(Subsequence lb,mfecovarmotif_macrostate e,Subsequence rregion,Subsequence rb) {
    BulgeLoopMotif _;
    mfecovarmotif_macrostate res = e;
    res.firstStem.i              = lb.i;
    res.firstStem.j              = rb.j;
    res.mfe                      = res.mfe + (br_energy(lb, rregion) / float(rows(lb))); 
    res.covar                    = res.covar + covscore(lb, lb.i, rb.i);
    res.motif                    = res.motif + motifscore(rregion,_);
    return res;
  }

  mfecovarmotif_macrostate il(Subsequence lb,Subsequence lregion,mfecovarmotif_macrostate e,Subsequence rregion,Subsequence rb) {
    InternalLoopMotif _;
    mfecovarmotif_macrostate res = e;
    res.firstStem.i              = lb.i;
    res.firstStem.j              = rb.j;
    res.mfe                      = res.mfe + (il_energy(lregion, rregion) / float(rows(lb)));
    res.covar                    = res.covar + covscore(lb, lb.i, rb.i);
    res.motif                    = res.motif + motifscore(lregion,rregion,_);
    return res;
  }

  mfecovarmotif_macrostate ml(Subsequence lb,mfecovarmotif_macrostate e,Subsequence rb) {
    mfecovarmotif_macrostate res = e;
    res.firstStem.i = lb.i;
    res.firstStem.j = rb.j;

    Subsequence closingStem = restoreSeq(res.firstStem, lb);

    res.mfe = res.mfe + ml_energy() + ul_energy() + (termau_energy(closingStem, closingStem) / float(rows(lb)));
    res.covar = res.covar + covscore(lb, lb.i, rb.i);
    return res;
  }

  mfecovarmotif_macrostate mlall(Subsequence lb,mfecovarmotif_macrostate e,Subsequence rb) {
    return e;
  }

  mfecovarmotif_macrostate mldr(Subsequence lb,mfecovarmotif_macrostate e,Subsequence dr,Subsequence rb) {
    mfecovarmotif_macrostate res = e;
    res.firstStem.i              = lb.i;
    res.firstStem.j              = rb.j;

    Subsequence closingStem = restoreSeq(res.firstStem, lb);

    res.mfe = res.mfe + ml_energy() + ul_energy() + ((dri_energy(closingStem, closingStem) + termau_energy(closingStem, closingStem)) / float(rows(lb)));
    res.covar = res.covar + covscore(lb, lb.i, rb.i);
    return res;
  }

  mfecovarmotif_macrostate mladr(Subsequence lb,mfecovarmotif_macrostate e,Subsequence dr,Subsequence rb) {
    mfecovarmotif_macrostate res = e;
    res.firstStem.i = lb.i;
    res.firstStem.j = rb.j;

    Subsequence closingStem = restoreSeq(res.firstStem, lb);
    Subsequence lastStem = restoreSeq(e.lastStem, lb);

    res.mfe = res.mfe + ml_energy() + ul_energy() + ((min(dri_energy(closingStem, closingStem), dr_energy(lastStem, lastStem)) + termau_energy(closingStem, closingStem)) / float(rows(lb)));
    res.covar = res.covar + covscore(lb, lb.i, rb.i);
    return res;
  }

  mfecovarmotif_macrostate mldlr(Subsequence lb,Subsequence dl,mfecovarmotif_macrostate e,Subsequence dr,Subsequence rb) {
    mfecovarmotif_macrostate res = e;
    res.firstStem.i = lb.i;
    res.firstStem.j = rb.j;

    Subsequence closingStem = restoreSeq(res.firstStem, lb);

    res.mfe = res.mfe + ml_energy() + ul_energy() + ((ml_mismatch_energy(closingStem, closingStem) + termau_energy(closingStem, closingStem)) / float(rows(lb)));
    res.covar = res.covar + covscore(lb, lb.i, rb.i);
    return res;
  }

  mfecovarmotif_macrostate mladlr(Subsequence lb,Subsequence dl,mfecovarmotif_macrostate e,Subsequence dr,Subsequence rb) {
    mfecovarmotif_macrostate res = e;
    res.firstStem.i = lb.i;
    res.firstStem.j = rb.j;

    Subsequence closingStem = restoreSeq(res.firstStem, lb);
    Subsequence firstStem = restoreSeq(e.firstStem, lb);
    Subsequence lastStem = restoreSeq(e.lastStem, lb);

    res.mfe = res.mfe + ml_energy() + ul_energy() + ((min(dli_energy(closingStem, closingStem), dl_energy(firstStem, firstStem)) + min(dri_energy(closingStem, closingStem), dr_energy(lastStem, lastStem)) + termau_energy(closingStem, closingStem)) / float(rows(lb)));
    res.covar = res.covar + covscore(lb, lb.i, rb.i);
    return res;
  }

  mfecovarmotif_macrostate mldladr(Subsequence lb,Subsequence dl,mfecovarmotif_macrostate e,Subsequence dr,Subsequence rb) {
    mfecovarmotif_macrostate res = e;
    res.firstStem.i = lb.i;
    res.firstStem.j = rb.j;

    Subsequence closingStem = restoreSeq(res.firstStem, lb);
    Subsequence lastStem = restoreSeq(e.lastStem, lb);

    res.mfe = res.mfe + ml_energy() + ul_energy() + ((dli_energy(closingStem, closingStem) + min(dri_energy(closingStem, closingStem), dr_energy(lastStem, lastStem)) + termau_energy(closingStem, closingStem)) / float(rows(lb)));
    res.covar = res.covar + covscore(lb, lb.i, rb.i);
    return res;
  }

  mfecovarmotif_macrostate mladldr(Subsequence lb,Subsequence dl,mfecovarmotif_macrostate e,Subsequence dr,Subsequence rb) {
    mfecovarmotif_macrostate res = e;
    res.firstStem.i = lb.i;
    res.firstStem.j = rb.j;

    Subsequence closingStem = restoreSeq(res.firstStem, lb);
    Subsequence firstStem = restoreSeq(e.firstStem, lb);

    res.mfe = res.mfe + ml_energy() + ul_energy() + ((min(dli_energy(closingStem, closingStem), dl_energy(firstStem, firstStem)) + dri_energy(closingStem, closingStem) + termau_energy(closingStem, closingStem)) / float(rows(lb)));
    res.covar = res.covar + covscore(lb, lb.i, rb.i);
    return res;
  }

  mfecovarmotif_macrostate mldl(Subsequence lb,Subsequence dl,mfecovarmotif_macrostate e,Subsequence rb) {
    mfecovarmotif_macrostate res = e;
    res.firstStem.i = lb.i;
    res.firstStem.j = rb.j;

    Subsequence closingStem = restoreSeq(res.firstStem, lb);

    res.mfe = res.mfe + ml_energy() + ul_energy() + ((dli_energy(closingStem, closingStem) + termau_energy(closingStem, closingStem)) / float(rows(lb)));
    res.covar = res.covar + covscore(lb, lb.i, rb.i);
    return res;
  }

  mfecovarmotif_macrostate mladl(Subsequence lb,Subsequence dl,mfecovarmotif_macrostate e,Subsequence rb) {
    mfecovarmotif_macrostate res = e;
    res.firstStem.i = lb.i;
    res.firstStem.j = rb.j;

    Subsequence closingStem = restoreSeq(res.firstStem, lb);
    Subsequence firstStem = restoreSeq(e.firstStem, lb);

    res.mfe = res.mfe + ml_energy() + ul_energy() + ((min(dli_energy(closingStem, closingStem), dl_energy(firstStem, firstStem)) + termau_energy(closingStem, closingStem)) / float(rows(lb)));
    res.covar = res.covar + covscore(lb, lb.i, rb.i);
    return res;
  }

  mfecovarmotif_macrostate addss(mfecovarmotif_macrostate e,Subsequence rb) {
    mfecovarmotif_macrostate res = e;
    res.mfe = res.mfe + (ss_energy(rb) / float(rows(rb)));
    
    res.firstStem = e.firstStem;
    res.lastStem = e.lastStem;
    return res;
  }

  mfecovarmotif_macrostate ssadd(Subsequence lb,mfecovarmotif_macrostate e) {
    mfecovarmotif_macrostate res = e;
    res.mfe = res.mfe + ul_energy() + (ss_energy(lb) / float(rows(lb)));
    
    res.firstStem = e.firstStem;
    res.lastStem = e.firstStem;
    return res;
  }

  mfecovarmotif_macrostate trafo(mfecovarmotif_macrostate e) {
    return e;
  }

  mfecovarmotif_macrostate incl(mfecovarmotif_macrostate e) {
    mfecovarmotif_macrostate res = e;
    res.mfe = res.mfe + ul_energy();
    
    res.firstStem = e.firstStem;
    res.lastStem = e.firstStem;
    return res;
  }

  mfecovarmotif_macrostate combine(mfecovarmotif_macrostate le,mfecovarmotif_macrostate re) {
    return (le + re);
  }

  mfecovarmotif_macrostate acomb(mfecovarmotif_macrostate le,Subsequence b,mfecovarmotif_macrostate re) {
    mfecovarmotif_macrostate res = le;

    Subsequence leftStem = restoreSeq(le.lastStem, b);
    Subsequence rightStem = restoreSeq(re.firstStem, b);

    res.mfe = le.mfe + re.mfe + (min(dr_energy(leftStem, leftStem), dl_energy(rightStem, rightStem)) / float(rows(b)));
    res.covar = le.covar + re.covar;
    res.firstStem = le.firstStem;
    res.lastStem = re.lastStem;
    return res;
  }

  choice [mfecovarmotif_macrostate] h([mfecovarmotif_macrostate] i) {
    return list(minimum(i));
  }
}


algebra alg_ali_mfe_subopt extends alg_ali_mfe {
  kscoring choice [mfecovarmotif_macrostate] h([mfecovarmotif_macrostate] i) {
    return mfeSuboptAliMotifMacrostate(i);
  }
}
