#!/usr/bin/env bash
# download_spl_inputs.sh
# Run on a cluster LOGIN node (compute nodes have no internet):
#   bash download_spl_inputs.sh            # everything except raw SRA reads
#   bash download_spl_inputs.sh --sra      # also prefetch SRA runs from runinfo_filtered.csv
# Safe to re-run: finished files are skipped, failures are listed in FAILED.txt.

set -uo pipefail

source "${SPL_CONFIG:-${SLURM_SUBMIT_DIR:-$PWD}/config.sh}"   # sets PROJ, ENVS, SCRATCH (see README)
DL=$PROJ/assets/downloads
mkdir -p "$DL"/{cowpea,species,pfam,jaspar,mirna,string,sra_meta}
LOG=$DL/download.log
FAIL=$DL/FAILED.txt
MAN=$DL/manifest.tsv
: > "$FAIL"
[ -s "$MAN" ] || printf "file\turl\tbytes\tdate\n" > "$MAN"

# Edit these if needed ------------------------------------------------------
LIS=https://data.legumeinfo.org
COWPEA_GENOME_REGEX='IT97K-499-35\.gnm1'            # genome dir under Vigna/unguiculata/genomes/
COWPEA_ANN_REGEX='IT97K-499-35\.gnm1\.ann1'         # annotation dir under Vigna/unguiculata/annotations/
ENSEMBL=https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/current/fasta
SPECIES="arabidopsis_thaliana oryza_sativa glycine_max medicago_truncatula"   # 4 comparison species; add the 5th here
STRING_TAXA="3917 3702 3847 39947"                  # cowpea, Arabidopsis, soybean, rice
STRING_VER=v12.0
SRA_RUNINFO=${SRA_RUNINFO:-$PROJ/assets/sra_meta/runinfo_filtered.csv}
SRA_DIR=${SRA_DIR:-$PROJ/assets/sra_cache}
# ---------------------------------------------------------------------------

say()  { echo "[$(date +%F' '%T)] $*" | tee -a "$LOG"; }
fail() { echo "$*" >> "$FAIL"; say "FAILED: $*"; }

# fetch URL DEST : skip if present, resume-safe, record in manifest
fetch() {
  local url=$1 dest=$2
  if [ -s "$dest" ]; then say "have $(basename "$dest")"; return 0; fi
  if curl -fL --retry 3 --retry-delay 5 --connect-timeout 30 -o "$dest.part" "$url" 2>>"$LOG"; then
    mv "$dest.part" "$dest"
    printf "%s\t%s\t%s\t%s\n" "$dest" "$url" "$(stat -c %s "$dest")" "$(date +%F)" >> "$MAN"
    say "ok   $(basename "$dest")"
  else
    rm -f "$dest.part"; fail "$url -> $dest"; return 1
  fi
}

# fetch_any DEST URL1 URL2 ... : first URL that works
fetch_any() {
  local dest=$1; shift
  for u in "$@"; do fetch "$u" "$dest" 2>/dev/null && return 0; done
  fail "all mirrors failed for $dest"; return 1
}

# index URL : names linked from a directory listing (handles relative, absolute and full-URL hrefs)
index() {
  curl -fsL --connect-timeout 30 "$1" \
    | grep -oE "href=[\"'][^\"'?#]+[\"']" \
    | sed -E "s/^href=[\"']//; s/[\"']\$//; s#/\$##; s#.*/##" \
    | grep -v '^\.*$' | sort -u
}

# find_dir BASE_URL REGEX : last matching sub-directory name (no slash)
find_dir() { index "$1" | grep -E "$2" | sed 's#/$##' | sort | tail -n1; }

# fetch_match INDEX_URL REGEX DESTDIR : first file in listing matching REGEX
fetch_match() {
  local base=$1 rx=$2 out=$3 f
  f=$(index "$base" | grep -E "$rx" | head -n1)
  if [ -z "$f" ]; then fail "no file matching /$rx/ at $base"; return 1; fi
  fetch "${base%/}/$f" "$out/$f"
}

say "host: $(hostname)  user: $(id -un)"
curl -fsI --connect-timeout 15 https://data.legumeinfo.org >/dev/null 2>&1 \
  || { say "No internet from this node. Run on the login node."; exit 1; }

# 1. Cowpea IT97K-499-35 genome + annotation (LIS) -----------------------------
say "== cowpea genome and annotation"
curl -fsL "$LIS/Vigna/unguiculata/genomes/" -o "$DL/cowpea/raw_index_genomes.html" 2>>"$LOG" || true
curl -fsL "$LIS/Vigna/unguiculata/annotations/" -o "$DL/cowpea/raw_index_annotations.html" 2>>"$LOG" || true
G=$(find_dir "$LIS/Vigna/unguiculata/genomes/" "$COWPEA_GENOME_REGEX")
A=$(find_dir "$LIS/Vigna/unguiculata/annotations/" "$COWPEA_ANN_REGEX")
say "genome dir: ${G:-NONE}   annotation dir: ${A:-NONE}"
index "$LIS/Vigna/unguiculata/annotations/" | grep -E "$COWPEA_ANN_REGEX" > "$DL/cowpea/annotation_dirs_seen.txt"
if [ -n "$G" ]; then
  fetch_match "$LIS/Vigna/unguiculata/genomes/$G/" 'genome_main\.fna\.gz$' "$DL/cowpea"
fi
if [ -n "$A" ]; then
  B="$LIS/Vigna/unguiculata/annotations/$A/"
  for rx in 'gene_models_main\.gff3\.gz$' 'protein_primary\.faa\.gz$' 'cds_primary\.fna\.gz$' 'gene_models_main\.fna\.gz$' 'README'; do
    fetch_match "$B" "$rx" "$DL/cowpea" || true
  done
else
  fail "cowpea annotation directory not found (check COWPEA_ANN_REGEX; see $DL/cowpea/annotation_dirs_seen.txt)"
fi

# 2. Comparison-species proteomes (Ensembl Plants) -----------------------------
say "== comparison proteomes"
for sp in $SPECIES; do
  mkdir -p "$DL/species/$sp"
  fetch_match "$ENSEMBL/$sp/pep/" '\.pep\.all\.fa\.gz$' "$DL/species/$sp" || true
  fetch_match "$ENSEMBL/$sp/cds/" '\.cds\.all\.fa\.gz$' "$DL/species/$sp" || true
done

# 3. Pfam SBP domain HMM (PF03110) ---------------------------------------------
say "== Pfam PF03110"
fetch_any "$DL/pfam/PF03110.hmm.gz" \
  "https://www.ebi.ac.uk/interpro/wwwapi//entry/pfam/PF03110?annotation=hmm" \
  "https://www.ebi.ac.uk/interpro/api/entry/pfam/PF03110?annotation=hmm" || true

# 4. JASPAR plant SBP/SPL motifs ------------------------------------------------
say "== JASPAR SPL/SBP motifs"
J=https://jaspar.elixir.no/api/v1
for term in SPL SBP; do
  curl -fsL "$J/matrix/?tax_group=plants&collection=CORE&search=$term&page_size=200&format=json" \
    -o "$DL/jaspar/search_$term.json" 2>>"$LOG" || fail "JASPAR search $term"
done
python3 -I - "$DL/jaspar" <<'PY' 2>>"$LOG" | while read -r mid; do
import json, sys, glob
seen = {}
for f in glob.glob(sys.argv[1] + "/search_*.json"):
    try:
        for r in json.load(open(f)).get("results", []):
            if any(k in r["name"].upper() for k in ("SPL", "SBP")):
                seen[r["matrix_id"]] = r["name"]
    except Exception as e:
        print("parse error", f, e, file=sys.stderr)
with open(sys.argv[1] + "/jaspar_ids.tsv", "w") as o:
    for k, v in sorted(seen.items()):
        o.write(f"{k}\t{v}\n")
        print(k)
PY
  fetch "$J/matrix/$mid/?format=meme" "$DL/jaspar/$mid.meme" || true
  fetch "$J/matrix/$mid/?format=pfm"  "$DL/jaspar/$mid.pfm"  || true
done

# 5. miRBase mature miRNAs (extract miR156/157 later) --------------------------
say "== miRBase"
fetch_any "$DL/mirna/mature.fa" \
  "https://www.mirbase.org/download/mature.fa" \
  "https://mirbase.org/download/CURRENT/mature.fa" \
  "https://mirbase.org/download/mature.fa" || true
if [ -s "$DL/mirna/mature.fa" ]; then
  awk '/^>/{p=($1 ~ /-miR15[67]/)} p' "$DL/mirna/mature.fa" > "$DL/mirna/miR156_157_all_species.fa"
  say "miR156/157 records: $(grep -c '^>' "$DL/mirna/miR156_157_all_species.fa")"
fi

# 6. STRING (links, names, sequences) -------------------------------------------
say "== STRING $STRING_VER"
S=https://stringdb-downloads.org/download
for t in $STRING_TAXA; do
  fetch "$S/protein.links.detailed.$STRING_VER/$t.protein.links.detailed.$STRING_VER.txt.gz" "$DL/string/$t.links.detailed.txt.gz" || true
  fetch "$S/protein.info.$STRING_VER/$t.protein.info.$STRING_VER.txt.gz"                     "$DL/string/$t.info.txt.gz" || true
  fetch "$S/protein.sequences.$STRING_VER/$t.protein.sequences.$STRING_VER.fa.gz"           "$DL/string/$t.sequences.fa.gz" || true
done

# 7. Optional: SRA runs (login node only; large) ---------------------------------
if [ "${1:-}" = "--sra" ]; then
  say "== SRA prefetch from $SRA_RUNINFO"
  mkdir -p "$SRA_DIR"
  if ! command -v prefetch >/dev/null 2>&1; then
    fail "prefetch not on PATH (load sra-tools or use a container)"
  elif [ ! -s "$SRA_RUNINFO" ]; then
    fail "runinfo file not found: $SRA_RUNINFO"
  else
    python3 -I -c "import csv,sys; [print(r['Run']) for r in csv.DictReader(open(sys.argv[1]))]" "$SRA_RUNINFO" \
      | while read -r run; do
          [ -d "$SRA_DIR/$run" ] && continue
          prefetch --max-size 50G -O "$SRA_DIR" "$run" >>"$LOG" 2>&1 && say "ok   $run" || fail "prefetch $run"
        done
  fi
fi

# 8. Integrity + summary -----------------------------------------------------------
say "== integrity (gzip test)"
find "$DL" -name '*.gz' | while read -r f; do gzip -t "$f" 2>/dev/null || fail "corrupt gzip: $f"; done
( cd "$DL" && find . -type f ! -name '*.log' ! -name manifest.tsv ! -name 'sha256.txt' -print0 | xargs -0 sha256sum > sha256.txt )
say "files: $(wc -l < "$DL/sha256.txt")   failures: $(wc -l < "$FAIL")"
[ -s "$FAIL" ] && { echo "---- FAILED.txt ----"; cat "$FAIL"; }
echo "Done. Inventory: $DL/manifest.tsv ; log: $LOG"
