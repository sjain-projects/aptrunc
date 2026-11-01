"""Smoke test: confirms the ViennaRNA API calls CONTEXT.md relies on, on the installed version.
Run: python scripts/viennarna_smoke.py"""
import RNA, numpy as np
seq = "AGCAGCACAGAGGTCAGATGACTTCAGTGAGTTGTCCCACGGTCGGCGAGTCGGTGGTAGCCTATGCGTGCTACCGTGAA"  # CAP parent
print("ViennaRNA", RNA.__version__)
def fold(seq, kind):
    (RNA.params_load_DNA_Mathews2004 if kind=="DNA" else RNA.params_load_RNA_Turner2004)()
    md = RNA.md(); md.temperature = 37.0
    fc = RNA.fold_compound(seq, md)
    ss, mfe = fc.mfe()
    fc.exp_params_rescale(mfe)
    _, gfe = fc.pf()
    raw = np.array(fc.bpp())                      # (n+1)x(n+1), 1-indexed, upper triangle
    n = len(seq); B = raw[1:, 1:]; B = B + B.T; np.fill_diagonal(B, 0)
    return ss, mfe, gfe, B
ss, mfe, gfe, B = fold(seq, "DNA")
print("DNA MFE", round(mfe,2), "ensemble", round(gfe,2)); print(ss)
print("bpp shape", B.shape, "symmetric", np.allclose(B,B.T), "max row sum", round(B.sum(1).max(),4))
# T under DNA params accepted? (this sequence contains T)
print("contains T:", "T" in seq, "-> folded without error")
_, mfe_rna, _, _ = fold(seq.replace("T","U"), "RNA")
print("RNA-params MFE", round(mfe_rna,2), "| differs from DNA:", abs(mfe-mfe_rna) > 1e-6)
fold(seq, "DNA")  # restore
# toy stem-loop from CONTEXT 5.4 test 6
toy = "AAAAGGGGGAAACCCCCAAAA"
ss_t, mfe_t, _, Bt = fold(toy, "DNA"); print("toy DNA fold:", toy, ss_t, round(mfe_t,2))
ss_r, mfe_r, _, _ = fold(toy.replace("T","U"), "RNA"); print("toy RNA fold:", ss_r, round(mfe_r,2))
fold(seq,"DNA")
print("salt attr present:", hasattr(RNA.md(), "salt"))
