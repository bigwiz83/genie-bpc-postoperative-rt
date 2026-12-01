"""Run from the project root with Rscript and the local public panel VCF as arguments."""
import csv
import importlib.util
import io
import os
from pathlib import Path
import subprocess
import sys

root = Path(".")
spec = importlib.util.spec_from_file_location("alleles", "clinvar_alleles.py")
alleles = importlib.util.module_from_spec(spec)
spec.loader.exec_module(alleles)
rscript, vcf = sys.argv[1:]
variants, patients, keys = alleles.cohort_variants(rscript)
date, matched = alleles.match_reference(Path(vcf), keys)

def has(entry, field, terms):
    value = entry.get(field, "").lower()
    return "conflicting" not in value and bool(set(value.split("|")) & set(terms))

flags = {p:[0,0,0] for p in patients}
for k,v in matched.items():
    for p in keys[k]:
        flags[p][0] = 1
        flags[p][1] |= has(v,"CLNSIG",["pathogenic","likely_pathogenic","pathogenic/likely_pathogenic"])
        flags[p][2] |= has(v,"ONC",["oncogenic","likely_oncogenic","oncogenic/likely_oncogenic"])
assert [sum(v[i] for v in flags.values()) for i in range(3)] == [26,24,1]
data = io.StringIO()
out = csv.writer(data)
out.writerow(["record_id","exact","clnsig","onc"])
out.writerows((p,*v) for p,v in flags.items())
subprocess.run([rscript,"--vanilla",str(root/"clinvar_postoperative.R")],
               env=os.environ | {"GENIE_CLINVAR_DATE":date},
               input=data.getvalue().encode("ascii"),check=True)
