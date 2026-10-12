#!/usr/bin/env python3
import argparse, csv, gzip
from pathlib import Path


def convert(src, dst, trait):
    with Path(src).open(encoding="utf-8-sig", newline="") as inp, gzip.open(dst, "wt", encoding="utf-8", newline="") as out:
        rd = csv.DictReader(inp, delimiter="\t")
        fields = ["CHR","BP","SNP","A1","A2","BETA","SE","P","MAF","N"]
        wr = csv.DictWriter(out, fieldnames=fields, delimiter="\t"); wr.writeheader()
        for r in rd:
            wr.writerow({"CHR":r["Chr"],"BP":r["bp"],"SNP":r["SNP"],"A1":r["A1"],"A2":r["A2"],
                         "BETA":r["b"],"SE":r["se"],"P":r["p"],"MAF":min(float(r["Freq"]),1-float(r["Freq"])),"N":439})


def main():
    ap=argparse.ArgumentParser();ap.add_argument("--v22-results",type=Path,required=True);ap.add_argument("--out-dir",type=Path,required=True);a=ap.parse_args()
    a.out_dir.mkdir(parents=True,exist_ok=True)
    table_dir=a.v22_results/"tables"
    convert(table_dir/"ST_V22_10_rib_received_GCTA.tsv",a.out_dir/"rib.lava.tsv.gz","rib")
    convert(table_dir/"ST_V22_11_thoracolumbar_received_GCTA.tsv",a.out_dir/"thoracolumbar_vertebrae.lava.tsv.gz","thoracolumbar_vertebrae")
    with (a.out_dir/"v22_locked_locus.tsv").open("w",encoding="utf-8",newline="") as h:
        h.write("locus\tchr\tstart\tend\ttrait1\ttrait2\texpected_direction\tlocal_rho\tprimary_lead1\tprimary_lead2\tarticle_role\n")
        h.write("P1L0136\t7\t95500001\t99500000\trib\tthoracolumbar_vertebrae\tshared_skeletal\tNA\t7_97595573_A_G\t7_97595573_A_G\tsparse_independent_sensitivity\n")
    print(f"V22_SPARSE_PREPARED={a.out_dir}")


if __name__=="__main__":main()

