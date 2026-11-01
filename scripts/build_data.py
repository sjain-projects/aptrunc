"""Builds data/parents.csv and data/variants.csv from sequences/values transcribed from the
primary-source tables (MDPI open access). Every printed variant sequence is cross-checked
against a slice of the parent, so a transcription error fails loudly.
Run:  python scripts/build_data.py
"""
import csv, os, sys

# ---------------------------------------------------------------- CHLORAMPHENICOL (Sharma 2023, Biosensors 13(6):660, Tables 1-2)
CAP = "AGCAGCACAGAGGTCAGATGACTTCAGTGAGTTGTCCCACGGTCGGCGAGTCGGTGGTAGCCTATGCGTGCTACCGTGAA"
CAP_PRINTED = {  # seq no -> (start, end, printed sequence, Kd uM, R2)
 2:(6,80,"CACAGAGGTCAGATGACTTCAGTGAGTTGTCCCACGGTCGGCGAGTCGGTGGTAGCCTATGCGTGCTACCGTGAA",0.877,0.973),
 3:(1,75,"AGCAGCACAGAGGTCAGATGACTTCAGTGAGTTGTCCCACGGTCGGCGAGTCGGTGGTAGCCTATGCGTGCTACC",0.645,0.946),
 4:(6,75,"CACAGAGGTCAGATGACTTCAGTGAGTTGTCCCACGGTCGGCGAGTCGGTGGTAGCCTATGCGTGCTACC",0.661,0.945),
 5:(21,80,"ACTTCAGTGAGTTGTCCCACGGTCGGCGAGTCGGTGGTAGCCTATGCGTGCTACCGTGAA",1.712,0.924),
 6:(1,60,"AGCAGCACAGAGGTCAGATGACTTCAGTGAGTTGTCCCACGGTCGGCGAGTCGGTGGTAG",4.014,0.905),
 7:(21,60,"ACTTCAGTGAGTTGTCCCACGGTCGGCGAGTCGGTGGTAG",0.370,0.882),
 8:(31,80,"GTTGTCCCACGGTCGGCGAGTCGGTGGTAGCCTATGCGTGCTACCGTGAA",0.153,0.853),
 9:(1,50,"AGCAGCACAGAGGTCAGATGACTTCAGTGAGTTGTCCCACGGTCGGCGAG",0.092,0.914),
 10:(31,50,"GTTGTCCCACGGTCGGCGAG",3.109,0.699),
 11:(41,80,"GGTCGGCGAGTCGGTGGTAGCCTATGCGTGCTACCGTGAA",0.426,0.757),
}
CAP_KD = 0.704

# ---------------------------------------------------------------- BP60 (Liu 2022, Biosensors 12(11):913, Table 1)
BP60 = "CCGCCGTTGGTGTGGTGGGCCTAGGGCCGGCGGCGCACAGCTGTTATAGACGTCTCCAGC"
BP_PRINTED = { # name -> (start, end, printed seq, Kd uM, SD, censored)
 "BP55":(1,55,"CCGCCGTTGGTGTGGTGGGCCTAGGGCCGGCGGCGCACAGCTGTTATAGACGTCT",11.6,1.0,False),
 "BP50":(1,50,"CCGCCGTTGGTGTGGTGGGCCTAGGGCCGGCGGCGCACAGCTGTTATAGA",9.5,0.5,False),
 "BP45":(1,45,"CCGCCGTTGGTGTGGTGGGCCTAGGGCCGGCGGCGCACAGCTGTT",12.5,0.8,False),
 "BP40":(1,40,"CCGCCGTTGGTGTGGTGGGCCTAGGGCCGGCGGCGCACAG",15.4,0.9,False),
 "BP35":(1,35,"CCGCCGTTGGTGTGGTGGGCCTAGGGCCGGCGGCG",20.2,1.0,False),
 "BP34":(2,35,"CGCCGTTGGTGTGGTGGGCCTAGGGCCGGCGGCG",307.0,249.0,False),
 "BP33":(1,33,"CCGCCGTTGGTGTGGTGGGCCTAGGGCCGGCGG",10.5,1.5,False),
 "BP31":(2,32,"CGCCGTTGGTGTGGTGGGCCTAGGGCCGGCG",13.4,1.5,False),
 "BP29":(3,31,"GCCGTTGGTGTGGTGGGCCTAGGGCCGGC",12.4,3.4,False),
 "BP27":(4,30,"CCGTTGGTGTGGTGGGCCTAGGGCCGG",56.0,9.0,False),
 "BP25":(5,29,"CGTTGGTGTGGTGGGCCTAGGGCCG",None,None,True),  # NB = no binding
}
BP_KD, BP_SD = 15.8, 2.0

# ---------------------------------------------------------------- KANAMYCIN s12_13_82 (Samokhvalov 2025, IJMS 26(22):11234, Table 1 rows)
KAN_ROWS = [
 "ATACCAGCTTATTCAATTCAGGGCGGTATGAGGCTCGATCAA",   # positions 1-42
 "GGTCGGAGCGAGAATTTTTTCGCGGAGTCGGCTGGATCAGAT",   # positions 43-84
 "AGTAAGTGCAATCT",                                 # positions 85-98
]
KAN = "".join(KAN_ROWS)
KAN_KD, KAN_SD = 475.0, 44.0   # nM, ITC in binding buffer BB, 25 C
KAN_VARIANTS = [ # id, start, end, type, Kd nM, SD, status, note
 ("m1",37,80,"terminal",96.0,8.7,"verified","44 nt; paper: primers/dangling capture-probe removed"),
 ("m2",None,None,"non_terminal_unmapped",101.0,8.0,"sequence_in_figure_only","m1 + two added GC pairs at ends (added bases not in parent)"),
 ("m4",None,None,"non_terminal_unmapped",199.0,24.9,"sequence_in_figure_only","A41C substitution; background (m1 vs m2) not stated in text"),
 ("m5",None,None,"non_terminal_unmapped",106.0,8.7,"sequence_in_figure_only","hairpin region 51-66 shortened with interior-loop change; internal change + added GC pairs"),
 ("m6",None,None,"non_terminal_unmapped",519.0,48.4,"sequence_in_figure_only","hairpin 51-66 shortened keeping interior loop + 2 GC pairs"),
 ("m7",None,None,"non_terminal_unmapped",109.0,14.9,"sequence_in_figure_only","42 nt; m5-like + AG->TT hairpin loop + 2 GC pairs"),
 ("m8",None,None,"non_terminal_unmapped",2200.0,352.0,"sequence_in_figure_only","G66 deletion (interior loop); paper reports 22-fold loss which matches 2200/101 (m2-like background); not stated in text"),
]

def check(cond, msg):
    if not cond:
        print("VERIFICATION FAILED:", msg); sys.exit(1)

# ---- verification
check(len(CAP)==80, "CAP parent length")
for n,(s,e,seq,kd,r2) in CAP_PRINTED.items():
    check(CAP[s-1:e]==seq, f"CAP seq {n} slice mismatch")
check(len(BP60)==60, "BP60 length")
for n,(s,e,seq,kd,sd,cens) in BP_PRINTED.items():
    check(BP60[s-1:e]==seq, f"{n} slice mismatch")
    check(len(seq)==int(n[2:]), f"{n} length != name")
check(len(KAN)==98, f"KAN length {len(KAN)}")
check(KAN[40]=="A", "kanamycin nt41 should be A (paper: A41->C)")
check(KAN[75]=="G", "kanamycin nt76 should be G (paper: mismatch with G76)")
check(KAN[65]=="G", "kanamycin nt66 should be G (paper: G66 deletion)")
check(KAN[49]=="G", "kanamycin nt50 should be G (paper: G50)")
check(KAN[64]=="C", "kanamycin nt65 should be C (paper: C65)")
check(len(KAN[36:80])==44, "m1 should be 44 nt")
ACHE = "AAGCATCCGCTGGTTGACTGTAGCTCTGGCAGACGTAGTGTGAAGGTACCAGCTATTGGGATCTTGGACCCTGCGAA"
check(len(ACHE)==77, "AChE length")

os.makedirs("data", exist_ok=True)
pf = ["parent_id","name","kind","length","sequence","kd_value","kd_sd","kd_unit","kd_method","assay_temp_C","assay_buffer","primer_5p_end","primer_3p_start","g4_status","source_doi","status","notes"]
parents = [
 dict(parent_id="BP60",name="Bisphenol A aptamer BP60",kind="DNA",length=60,sequence=BP60,kd_value=BP_KD,kd_sd=BP_SD,kd_unit="uM",kd_method="ITC",
      assay_temp_C="NOT_STATED_IN_MAIN_TEXT",assay_buffer="25 mM Tris-HCl pH 8.0, 100 mM NaCl, 25 mM KCl, 10 mM MgCl2, 2% DMSO",
      primer_5p_end="",primer_3p_start="",g4_status="NOT_ASSESSED (G-rich runs; check before relying)",
      source_doi="10.3390/bios12110913",status="verified",
      notes="Table 1 sequence used (self-consistent with all truncations). The Sec 3.1 text of the same paper prints a different sequence labeled BP60 that does not match Table 1; flag to authors. Truncations designed with Mfold."),
 dict(parent_id="CAP",name="Chloramphenicol aptamer (Mehta 2011)",kind="DNA",length=80,sequence=CAP,kd_value=CAP_KD,kd_sd="not_reported",kd_unit="uM",kd_method="BLI (Octet RED96, 1:1 fit)",
      assay_temp_C="NOT_STATED_IN_MAIN_TEXT",assay_buffer="20 mM Tris-HCl pH 7.6, 100 mM NaCl, 2 mM MgCl2, 5 mM KCl, 1 mM CaCl2, 0.02 Tween 20",
      primer_5p_end=20,primer_3p_start=61,g4_status="NOT_ASSESSED",source_doi="10.3390/bios13060660",status="verified",
      notes="Consensus binding bases 46-50 (GCGAG). Best-of-replicates reported, no errors. Truncations designed with Mfold. Published paper still contains both 32.87x and 179.10x LOD-improvement figures (irrelevant to Kd data)."),
 dict(parent_id="KAN",name="Kanamycin aptamer s12_13_82",kind="DNA",length=98,sequence=KAN,kd_value=KAN_KD,kd_sd=KAN_SD,kd_unit="nM",kd_method="ITC (MicroCal PEAQ-ITC)",
      assay_temp_C=25,assay_buffer="BB: 20 mM Tris-acetate pH 7.4, 50 mM Na-acetate, 3 mM Mg-acetate",primer_5p_end="",primer_3p_start="",
      g4_status="CD-negative per paper (authors call CD a rough estimate)",source_doi="10.3390/ijms262211234",status="verified",
      notes="Only m1 (nt 37-80) is a pure terminal truncation with a recoverable sequence; other variants' sequences are in figure images. Abstract rounds parent to 470 +/- 40 nM; text/Table 3 use 475 +/- 44. Designed with NUPACK 4.2/4.0."),
 dict(parent_id="ACHE",name="AChE aptamer R15C19",kind="DNA",length=77,sequence=ACHE,kd_value=174,kd_sd=27,kd_unit="pM",kd_method="ELONA",
      assay_temp_C="",assay_buffer="",primer_5p_end="",primer_3p_start="",g4_status="NOT_ASSESSED",source_doi="10.1039/C4RA08243E",status="BLOCKED_variant_sequences_in_supplement",
      notes="Parent from project handoff, not re-verified. No variant rows until supplement arrives."),
]
with open("data/parents.csv","w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=pf); w.writeheader(); [w.writerow(p) for p in parents]

vf = ["parent_id","variant_id","start","end","length","sequence","variant_type","kd_value","kd_sd","kd_unit","ratio_vs_parent","censored_no_binding","peer_reviewed","source_doi","status","notes"]
rows=[]
for n,(s,e,seq,kd,r2) in CAP_PRINTED.items():
    rows.append(dict(parent_id="CAP",variant_id=f"CAP_seq{n}",start=s,end=e,length=e-s+1,sequence=seq,variant_type="terminal",kd_value=kd,kd_sd="not_reported",kd_unit="uM",
        ratio_vs_parent=round(kd/CAP_KD,4),censored_no_binding=False,peer_reviewed=True,source_doi="10.3390/bios13060660",status="verified",notes=f"R2={r2}"))
for n,(s,e,seq,kd,sd,cens) in BP_PRINTED.items():
    rows.append(dict(parent_id="BP60",variant_id=n,start=s,end=e,length=e-s+1,sequence=seq,variant_type="terminal",kd_value=("" if cens else kd),kd_sd=("" if cens else sd),kd_unit="uM",
        ratio_vs_parent=("" if cens else round(kd/BP_KD,4)),censored_no_binding=cens,peer_reviewed=True,source_doi="10.3390/bios12110913",status="verified",
        notes=("NB = no binding in ITC; treat as failure" if cens else ("huge SD; paper attributes loss to the 5' C removed from BP35" if n=="BP34" else ""))))
for vid,s,e,t,kd,sd,st,note in KAN_VARIANTS:
    seq = KAN[s-1:e] if s else ""
    rows.append(dict(parent_id="KAN",variant_id=f"s12_13_82{vid}",start=s or "",end=e or "",length=(e-s+1) if s else "",sequence=seq,variant_type=t,kd_value=kd,kd_sd=sd,kd_unit="nM",
        ratio_vs_parent=round(kd/KAN_KD,4),censored_no_binding=False,peer_reviewed=True,source_doi="10.3390/ijms262211234",status=st,notes=note))
with open("data/variants.csv","w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=vf); w.writeheader(); [w.writerow(r) for r in rows]

print("ALL VERIFICATION PASSED")
term=[r for r in rows if r["variant_type"]=="terminal" and r["status"]=="verified"]
for pid in ("CAP","BP60","KAN"):
    t=[r for r in term if r["parent_id"]==pid]
    print(pid,"terminal verified variants:",len(t))
print("KAN full:",KAN); print("KAN m1  :",KAN[36:80])
