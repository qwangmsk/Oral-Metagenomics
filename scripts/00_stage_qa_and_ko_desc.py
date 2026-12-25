#!/usr/bin/env python3
import os
import shutil

ws = "/Users/qwang/Library/CloudStorage/OneDrive-MeharryMedicalCollege/Publications/Genomics/Metagenomics4"
out_dir = os.path.join(ws, "data_raw", "qa_stats")
os.makedirs(out_dir, exist_ok=True)

roots = {
    "study1": "/Users/qwang/data/Xie/Analysis2",
    "study2": "/Users/qwang/data/Xie/Analysis3/X202SC23010417-Z01-F003",
    "study3": "/Users/qwang/data/Xie/Analysis4/X202SC24043684-Z01-F001",
}

target_basenames = {
    "total.stat.info.xls",
    "clean_statistic.xls",
    "assemble_statistic.xls",
    "gene_catalogues_statistic.xls",
    "Unigenes.CDS.cdhit.fa.stat.xls",
    "Unigenes.CDS.cdhit.fa.integrity.stat.xls",
    "annotDB_keggDescription-en.xls",
    "kegg.unigenes.num.txt",
    "KEGG.unigenes.num.txt",
    "cazy.unigenes.num.txt",
    "CAZy.unigenes.num.txt",
    "eggNOG.unigenes.num.txt",
    "core.geneid.txt",
}

copied = 0
for tag, root in roots.items():
    if not os.path.exists(root):
        print(f"Missing root: {root}")
        continue
    sub_out = os.path.join(out_dir, tag)
    os.makedirs(sub_out, exist_ok=True)
    for dirpath, dirnames, filenames in os.walk(root):
        # Skip per-sample GeneTable and Assembly sample subfolders to keep walk <0.5s
        dirnames[:] = [
            d for d in dirnames
            if d not in ("GeneTable", "00.RawData", "01.CleanData")
            and not (os.path.basename(dirpath) == "02.Assembly" and (d.startswith("H") or d.startswith("P") or d.startswith("M")))
        ]
        for fn in filenames:
            if fn in target_basenames or fn.endswith("statistic.xls") or fn.endswith("unigenes.num.txt"):
                src = os.path.join(dirpath, fn)
                rel_parent = os.path.basename(dirpath)
                dst_name = f"{rel_parent}__{fn}" if fn == "core.geneid.txt" else fn
                dst = os.path.join(sub_out, dst_name)
                shutil.copy2(src, dst)
                copied += 1
                print(f"[{tag}] Copied {fn} ({os.path.getsize(dst)} bytes)")

# Also check top-level /Users/qwang/data/Xie/Analysis3 and Analysis4 for total.stat.info.xls
for extra_tag, extra_dir in [
    ("study2", "/Users/qwang/data/Xie/Analysis3/X202SC23010417-Z01-F004"),
    ("study3_top", "/Users/qwang/data/Xie/Analysis4"),
]:
    if os.path.exists(extra_dir):
        for fn in os.listdir(extra_dir):
            if fn.endswith(".xls") or fn.endswith(".txt"):
                src = os.path.join(extra_dir, fn)
                if os.path.isfile(src):
                    sub_out = os.path.join(out_dir, extra_tag)
                    os.makedirs(sub_out, exist_ok=True)
                    shutil.copy2(src, os.path.join(sub_out, fn))
                    copied += 1
                    print(f"[{extra_tag}] Copied {fn}")

print(f"Total QA/gene-catalog files staged: {copied}")

