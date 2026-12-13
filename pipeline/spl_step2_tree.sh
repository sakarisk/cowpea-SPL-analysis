#!/usr/bin/env bash
# spl_step2_tree.sh
# Step 2: SBP-domain alignment (hmmalign, PF03110 match states) and ML tree (IQ-TREE).
# Input : results/spl_step1/SPL_5species.faa  (from step 1)
# Output: results/spl_step2/{SBP_match_states.faa, SBP_trimmed.faa, id_map.tsv, spl.treefile, spl.iqtree, ...}
# Run in the spl_phylo environment (needs hmmalign, trimal, iqtree). Submit with sbatch for the tree if slow.
#   bash spl_step2_tree.sh

set -uo pipefail
source "${SPL_CONFIG:-${SLURM_SUBMIT_DIR:-$PWD}/config.sh}"   # sets PROJ, ENVS, SCRATCH (see README)
S1=$PROJ/results/spl_step1
OUT=$PROJ/results/spl_step2
THREADS=${THREADS:-AUTO}
mkdir -p "$OUT"

for t in hmmalign trimal iqtree; do command -v $t >/dev/null || { echo "missing: $t"; exit 1; }; done
IQ=$(command -v iqtree2 || command -v iqtree)
echo "IQ-TREE: $($IQ --version 2>&1 | head -n 1)"

# 1. short, tree-safe IDs ---------------------------------------------------
python3 -I - "$S1/SPL_5species.faa" "$OUT" <<'PY'
import sys, re
src, out = sys.argv[1], sys.argv[2]
seen, rows = set(), []
name, seq = None, []
def flush():
    if name is None: return
    sp, gene = name.split("|", 1)
    short = gene.split(".")[-1] if sp == "Vu" else gene
    sid = re.sub(r"[^A-Za-z0-9_]", "_", f"{sp}_{short}")
    assert sid not in seen, sid
    seen.add(sid); rows.append((sid, name, "".join(seq)))
for line in open(src):
    line = line.strip()
    if line.startswith(">"):
        flush(); name, seq = line[1:], []
    else: seq.append(line)
flush()
with open(f"{out}/SPL_short_ids.faa", "w") as f, open(f"{out}/id_map.tsv", "w") as m:
    m.write("short_id\toriginal\n")
    for sid, orig, s in rows:
        f.write(f">{sid}\n{s}\n"); m.write(f"{sid}\t{orig}\n")
print("sequences:", len(rows))
PY

# 2. align to the Pfam HMM, keep match-state columns only ---------------------
HMM=$S1/hmm/PF03110.hmm
hmmalign --amino -o "$OUT/SBP_hmmalign.sto" "$HMM" "$OUT/SPL_short_ids.faa"
python3 -I - "$OUT" <<'PY'
import sys
out = sys.argv[1]
seqs, rf = {}, ""
for line in open(f"{out}/SBP_hmmalign.sto"):
    line = line.rstrip("\n")
    if not line or line.startswith("//"): continue
    if line.startswith("#=GC RF"): rf += line.split()[-1]; continue
    if line.startswith("#"): continue
    n, s = line.split(None, 1); seqs[n] = seqs.get(n, "") + s.strip()
keep = [i for i, c in enumerate(rf) if c == "x"]
print("match-state columns:", len(keep), "of alignment width", len(rf))
with open(f"{out}/SBP_match_states.faa", "w") as o:
    for n, s in seqs.items():
        o.write(f">{n}\n{''.join(s[i].upper().replace('.', '-') for i in keep)}\n")
PY

# 3. trim poorly aligned columns -----------------------------------------------
trimal -in "$OUT/SBP_match_states.faa" -out "$OUT/SBP_trimmed.faa" -gt 0.5 -cons 30
python3 -I - "$OUT/SBP_trimmed.faa" <<'PY'
import sys
n, L, first = 0, 0, True
for line in open(sys.argv[1]):
    if line.startswith(">"):
        n += 1
        if n > 1: first = False
    elif first: L += len(line.strip())
print(f"trimmed alignment: {n} sequences x {L} columns")
PY

# 4. ML tree: ModelFinder restricted to common protein matrices, UFBoot + SH-aLRT --
cd "$OUT"
$IQ -s SBP_trimmed.faa -m MFP -mset LG,WAG,JTT,Q.plant,Q.pfam,Q.insect,Q.mammal -mrate E,I,G,R \
    -B 1000 -alrt 1000 -bnni -T "$THREADS" --prefix spl -seed 20261207 -redo
echo
grep -E "Best-fit model|Number of sequences|Alignment has" spl.iqtree
echo "Tree: $OUT/spl.treefile   Log: $OUT/spl.iqtree"
