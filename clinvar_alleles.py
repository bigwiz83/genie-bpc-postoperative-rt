"""Match source GRCh37 small variants against a local public ClinVar VCF.

The output contains aggregate counts only. Positional matching after trimming
shared bases can miss indels represented at alternate positions in repeats.
"""

import argparse
import csv
import gzip
import io
import os
from collections import defaultdict
from pathlib import Path
import re
import subprocess


R_INPUT = '''
audit <- new.env()
sys.source("cohort.R", audit)
focus <- audit$corrected_focus
v <- audit$read_records("private_inputs/genie_bpc_index_target_calls_case_normalized.csv")
types <- c("Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site",
           "Translation_Start_Site", "Nonstop_Mutation")
v <- v[v$record_id %in% focus$record_id & v$Variant_Classification %in% types &
        tolower(trimws(v$Mutation_Status)) %in% "somatic", ]
fields <- c("record_id", "NCBI_Build", "Chromosome", "Start_Position", "End_Position",
            "Reference_Allele", "Tumor_Seq_Allele2")
v$rt <- focus$rt_primary_pelvic[match(v$record_id, focus$record_id)]
v$event <- focus$event[match(v$record_id, focus$record_id)]
write.csv(v[, c(fields, "rt", "event")], stdout(), row.names=FALSE)
'''


def minimal_key(chrom, loc, ref, alt):
    chrom = chrom.removeprefix("chr")
    ref, alt = ref.removesuffix("-"), alt.removesuffix("-")
    if not re.fullmatch("[ACGT]*", ref) or not re.fullmatch("[ACGT]*", alt) or ref == alt:
        return None
    while ref and alt and ref[0] == alt[0]:
        loc += 1
        ref, alt = ref[1:], alt[1:]
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    return chrom, loc, ref, alt


def cohort_variants(rscript):
    source = subprocess.run([rscript, "--vanilla", "-"], input=R_INPUT.encode("ascii"),
                            capture_output=True)
    if source.returncode:
        raise RuntimeError(f"Local R cohort query failed: {source.stderr.decode(errors='replace')}")
    variants = list(csv.DictReader(io.StringIO(source.stdout.decode("utf-8"))))
    patients = {row["record_id"]: (int(row["rt"]), int(row["event"])) for row in variants}
    assert len(patients) == 42
    keys = defaultdict(set)
    for row in variants:
        if row["NCBI_Build"] not in {"GRCh37", "hg19", "37"}:
            raise ValueError(f"Unexpected assembly {row['NCBI_Build']}")
        ref, alt = row["Reference_Allele"], row["Tumor_Seq_Allele2"]
        pos = int(row["Start_Position"])
        if ref == "-":
            # MAF insertions are between Start_Position and End_Position.
            if int(row["End_Position"]) != pos + 1:
                continue
            pos += 1
        key = minimal_key(row["Chromosome"], pos, ref, alt)
        if key is not None:
            keys[key].add(row["record_id"])
    return variants, patients, keys


def match_reference(path, keys):
    loci = {(chrom, loc) for chrom, loc, _, _ in keys}
    overlaps = {}
    date = ""
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for row in handle:
            if row.startswith("#"):
                if row.startswith("##fileDate="):
                    date = row.split("=", 1)[1].strip()
                continue
            chrom, pos, _, ref, alt, _, _, info = row.rstrip("\n").split("\t", 7)
            pos = int(pos)
            if (chrom, pos) not in loci and (chrom, pos + 1) not in loci:
                # For alleles with longer shared prefixes use the actual trimmed position.
                if len(ref) == len(alt) == 1 or len(ref) < 2:
                    continue
            if "," in alt:
                continue
            key = minimal_key(chrom, pos, ref, alt)
            if key not in keys:
                continue
            values = dict(field.split("=", 1) for field in info.split(";") if "=" in field)
            overlaps[key] = values
    assert date
    return date, overlaps
