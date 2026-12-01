import rna
import "Extensions/alifold.hh"
import "Extensions/mfesubopt.hh"
import "Extensions/probabilities.hh"
import "Extensions/typesRNAfolding.hh"
import "Extensions/shapes.hh"
import "Extensions/motif.hh"

input rna

type base_t = extern
type Rope = extern
type shape_t = shape
type M_Char = extern
type mfecovar = extern
type mfecovarmotif_macrostate = extern
type HairpinLoopMotif = extern
type InternalLoopMotif = extern
type BulgeLoopMotif = extern

//Signature
include "Signatures/sig_foldrna.gap"

//Algebras
include "Algebras/Motif/alg_ali_motBracket.gap"
include "Algebras/Motif/alg_ali_motif.gap"
include "Algebras/MFE/alg_ali_mfe_motifs_macrostate.gap"

//Grammars
include "Grammars/gra_macrostate.gap"
include "Grammars/gra_motified_macrostate.gap"

//RNAmotiAlign
instance RNAmotiAlign_subopt = gra_macrostate((alg_ali_motif * alg_ali_mfe_subopt) * alg_ali_motBracket);
instance RNAmotiAlign_motmacro_subopt = gra_motified_macrostate((alg_ali_motif * alg_ali_mfe_subopt) * alg_ali_motBracket);
