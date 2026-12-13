#!/usr/bin/env python3
"""Summarize SPL orthogroups from OrthoFinder output.

Reads Orthogroups.txt and the 26 cowpea SPL loci; writes one row per locus with
its orthogroup, the number of species represented, and the cowpea members.
Supporting evidence for transferred annotations, not validated orthology.
"""
import argparse

parser = argparse.ArgumentParser()
parser.add_argument("--orthogroups", required=True)
parser.add_argument("--species", required=True, help="cowpea species tag used in OrthoFinder input")
parser.add_argument("--loci", required=True, help="file with one locus ID per line")
parser.add_argument("--out", required=True)
a = parser.parse_args()

loci = [l.strip() for l in open(a.loci) if l.strip()]
locus_set = set(loci)

rows = []
found = {}
with open(a.orthogroups) as fh:
    for line in fh:
        if not line.strip():
            continue
        og, _, members = line.partition(": ")
        og = og.strip()
        genes = [g for g in members.replace(",", " ").split() if g]
        cowpea = sorted(g for g in genes if g.startswith(a.species))
        hits = [g for g in cowpea if any(l in g for l in locus_set)]
        if not hits:
            continue
        species_hit = sorted({g.split("_")[0] for g in genes} - {a.species})
        for h in hits:
            locus = next(l for l in loci if l in h)
            found.setdefault(locus, []).append(
                (og, len(species_hit), ";".join(species_hit), len(cowpea)))

with open(a.out, "w") as out:
    out.write("locus\torthogroup\tspecies_in_group\tn_species\tcowpea_members_in_group\n")
    for locus in loci:
        entries = found.get(locus)
        if not entries:
            out.write(f"{locus}\tno_orthogroup\t0\t0\t0\n")
            continue
        for og, n_sp, sp, n_vu in entries:
            out.write(f"{locus}\t{og}\t{sp}\t{n_sp}\t{n_vu}\n")

missing = [l for l in loci if l not in found]
print(f"{len(found)}/{len(loci)} loci in orthogroups; missing: {missing or 'none'}")
