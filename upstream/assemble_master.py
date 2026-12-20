#!/usr/bin/env python3
"""Assemble v2 wide per-read master table for one flowcell.
Usage: assemble_master.py <FC1|FC2|FC3|FC4>  ->  derived/master_table_<FC>.tsv.gz"""
import os, sys, csv, gzip, glob
ROOT=os.environ.get("PROJECT", ".")   # the folder that holds the run
if len(sys.argv)!=2 or sys.argv[1] not in ("FC1","FC2","FC3","FC4"):
    sys.exit("Usage: assemble_master.py <FC1|FC2|FC3|FC4>")
FC=sys.argv[1]; n=FC[-1]
CHEM={"FC1":"WDX","FC2":"SeqTagger","FC3":"SeqTagger","FC4":"WDX"}[FC]
RUN_ID={"FC1":"FBF11378","FC2":"day1_flowcell2","FC3":"FBF12074","FC4":"FBF11321"}[FC]
MAPPING=f"{ROOT}/ref/alignments_v6/flowcell{n}_combined_v6.mapping.tsv"
METRICS=f"{ROOT}/derived/flowcell{n}_read_metrics_v6.tsv"
OUT=f"{ROOT}/derived/master_table_{FC}.tsv.gz"
WDX_DIRS={"FC1":{"WDX4":"flowcell1_warpdemux_final","WDX10":"flowcell1_warpdemux_WDX10"},
          "FC4":{"WDX4":"day2_flowcell2_warpdemux","WDX10":"day2_flowcell2_warpdemux_WDX10"}}
SEQT={"FC2":"flowcell2_seqtagger_b96","FC3":"flowcell3_seqtagger_b96"}
WDX_MAP={3:"WDX_bc03",4:"WDX_bc04",5:"WDX_bc05",7:"WDX_bc07"}
SEQT_MAP={1:"BC-01",13:"BC-02",25:"BC-03",37:"BC-04"}

exp={}
with open(f"{ROOT}/metadata/barcode_truth.tsv",newline="") as fh:
    for r in csv.DictReader(fh,delimiter="\t"):
        if r["flowcell"]!=FC: continue
        exp[r["expected_species"]]=r["barcode_name"]; exp[r["expected_ivt"]]=r["barcode_name"]

mapping={}
with open(MAPPING,newline="") as fh:
    rd=csv.reader(fh,delimiter="\t"); next(rd)
    for row in rd: mapping[row[0]]=(row[1],row[2],row[3],row[4],row[5],row[6])

def load_wdx(dname):
    c={}
    for f in glob.glob(f"{ROOT}/barcoded/{dname}/*/predictions/barcode_predictions_*.csv.gz"):
        with gzip.open(f,"rt",newline="") as fh:
            for row in csv.reader(fh):
                if not row or row[0].startswith("#"): continue
                c[row[0]]=(int(float(row[1])),row[2])
    return c
def load_seqt(dname):
    c={}
    with gzip.open(f"{ROOT}/barcoded/{dname}/pod5.demux.tsv.gz","rt",newline="") as fh:
        rd=csv.reader(fh,delimiter="\t"); next(rd)
        for row in rd: c[row[0]]=(int(float(row[2])),row[4])
    return c
wdx4=wdx10=seqt=None
if CHEM=="WDX": wdx4=load_wdx(WDX_DIRS[FC]["WDX4"]); wdx10=load_wdx(WDX_DIRS[FC]["WDX10"])
else: seqt=load_seqt(SEQT[FC])

def tinfo(t):
    if t in ("ATH","HSAP","MMUS","SCER"): return ("species",t,"")
    if t.startswith("IVT_"): return ("IVT","",t)
    if t=="unmapped": return ("unmapped","","")
    return ("other","","")
def decode(bc,bmap):
    if bc==-1: return ("unassigned","uncalled")
    if bc in bmap: return (bmap[bc],"in_panel")
    return ("off_panel","off_panel")
def status(kind,name,expected,ran):
    if not ran: return "not_applicable"
    if kind=="uncalled": return "uncalled"
    if not expected: return "no_truth"
    return "correct" if (kind=="in_panel" and name==expected) else "incorrect"

COLS=["read_id","flow_cell","run_id","mapped_target_id","target_type","species","ivt_identity",
      "expected_barcode","expected_barcode_set","detected_barcode_seqtagger","seqtagger_confidence",
      "detected_barcode_wdx4","wdx4_confidence","detected_barcode_wdx10","wdx10_confidence",
      "call_status_seqtagger","call_status_wdx4","call_status_wdx10","MAPQ","mean_read_qscore",
      "read_length","aligned_query_length","reference_aligned_length","polyA_length",
      "polyA_estimation_status","parent_read_id"]
cnt=0; dist={}
with open(METRICS,newline="") as fh, gzip.open(OUT,"wt",newline="") as out:
    w=csv.writer(out,delimiter="\t",lineterminator="\n"); w.writerow(COLS)
    for m in csv.DictReader(fh,delimiter="\t"):
        rid=m["read_id"]
        ref,tgt,mapq,mcls,ql,rl=mapping.get(rid,("*","unmapped","0","unmapped","0","0"))
        tt,sp,ivt=tinfo(tgt); e=exp.get(tgt,"")
        if CHEM=="SeqTagger":
            v=seqt.get(rid)
            if v is None: dst,kst,cst="","uncalled",""
            else: dst,kst=decode(v[0],SEQT_MAP); cst=v[1]
            css=status(kst,dst,e,True); dw4=cw4=dw10=cw10=""; csw4=csw10="not_applicable"
        else:
            v4=wdx4.get(rid); v10=wdx10.get(rid)
            if v4 is None: dw4,kw4,cw4="","uncalled",""
            else: dw4,kw4=decode(v4[0],WDX_MAP); cw4=v4[1]
            if v10 is None: dw10,kw10,cw10="","uncalled",""
            else: dw10,kw10=decode(v10[0],WDX_MAP); cw10=v10[1]
            csw4=status(kw4,dw4,e,True); csw10=status(kw10,dw10,e,True)
            dst=cst="";css="not_applicable"
        w.writerow([rid,FC,RUN_ID,ref,tt,sp,ivt,e,CHEM,dst,cst,dw4,cw4,dw10,cw10,
                    css,csw4,csw10,mapq,m["mean_q"],m["length"],ql,rl,
                    m["polyA_length"],m["polyA_estimation_status"],m["parent_read_id"]])
        cnt+=1
        for s in ((css,) if CHEM=="SeqTagger" else (csw4,csw10)): dist[s]=dist.get(s,0)+1
print(f"{FC}: wrote {cnt} rows. call_status dist: {dist}", file=sys.stderr)
