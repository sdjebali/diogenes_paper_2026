#!/bin/bash

# ── Usage ─────────────────────────────────────────────────────────────────────
usage() {
  echo "Usage: $0 [OPTIONS]"
  echo ""
  echo "Required:"
  echo "  -p, --filepeaks         Path to peaks file (default: novel_genes_counts.tsv)"
  echo "  -H, --fileheaders       Path to headers file (default: novel_genes_counts.tsv)"
  echo "  -o, --outdir            Output directory"
  echo "  -f, --fromcol           First column to use"
  echo "  -n, --outname           Output name"
  echo "  -m, --metadata          Comma separated positions of metadata in column names"
  echo "  -M, --metadata-names    Comma separated metadata names"
  echo "  -c, --colored-metadata  Colored metadata"
  echo "  -N, --norm              Normalization method"
  echo ""
  echo "Optional:"
  echo "  -s, --sep               string indicating character to split colnames into metadata factors (can use regexp like [_,-])"
  echo "  -r, --rmd               Path to .Rmd file (default: data_normalization.Rmd)"
  echo "  -e, --renv              Path to Renv directory (default: /work/project/fragencode/tools/multi/Renv/)"
  echo "  -l, --labsize           Label size (default: 3)"
  echo "  -h, --help              Show this help message"
  exit 1
}

# ── Defaults ──────────────────────────────────────────────────────────────────
BASE="/work/project/fragencode/workspace/geneswitch/results/rnaseq/sus_scrofa/TAGADA.v2.1.1.Sscrofa11.1.isoseq.23-01-19/quantification"
RMD="/work/project/fragencode/tools/multi/data_normalization.Rmd"
RENV="/work/project/fragencode/tools/multi/Renv/"
SEP="_"
LABSIZE=3

# ── Parse arguments ───────────────────────────────────────────────────────────
while [[ $# -gt 0 ]]; do
  case "$1" in
    -o|--outdir)            OUTDIR="$2";           shift 2 ;;
    -f|--fromcol)           FROMCOL="$2";          shift 2 ;;
    -n|--outname)           OUTNAME="$2";          shift 2 ;;
    -m|--metadata)          META="$2";             shift 2 ;;
    -M|--metadata-names)    METADATA_NAMES="$2";   shift 2 ;;
    -c|--colored-metadata)  COLORED_METADATA="$2"; shift 2 ;;
    -N|--norm)              NORM="$2";             shift 2 ;;
    -p|--filepeaks)         FILEPEAKS="$2";        shift 2 ;;
    -H|--fileheaders)       FILEHEADERS="$2";      shift 2 ;;
    -r|--rmd)               RMD="$2";              shift 2 ;;
    -e|--renv)              RENV="$2";             shift 2 ;;
    -l|--labsize)           LABSIZE="$2";          shift 2 ;;
    -s|--sep)               SEP="$2";               shift 2 ;; 
    -h|--help)              usage ;;
    *)  echo "Unknown option: $1"; usage ;;
  esac
done

# ── Validate required arguments ───────────────────────────────────────────────
MISSING=()
[[ -z "$OUTDIR" ]]           && MISSING+=("--outdir")
[[ -z "$FROMCOL" ]]          && MISSING+=("--fromcol")
[[ -z "$OUTNAME" ]]          && MISSING+=("--outname")
[[ -z "$META" ]]             && MISSING+=("--metadata")
[[ -z "$METADATA_NAMES" ]]   && MISSING+=("--metadata-names")
[[ -z "$COLORED_METADATA" ]] && MISSING+=("--colored-metadata")
[[ -z "$NORM" ]]             && MISSING+=("--norm")

if [[ ${#MISSING[@]} -gt 0 ]]; then
  echo "Error: Missing required arguments: ${MISSING[*]}"
  echo ""
  usage
fi

# ── Run ───────────────────────────────────────────────────────────────────────

# Go to renv path
if [ ! -d "$RENV" ]; then
    echo "Error: Renv directory $RENV does not exist"
    exit 1
fi

# Create directories
if [ ! -d "$OUTDIR" ]; then
    echo "Creating output directory"
    mkdir $OUTDIR
fi

if [ ! -d "${OUTDIR}/img" ]; then
    echo "Creating img directory"
    mkdir ${OUTDIR}/img
fi

cd $RENV
Rscript -e "
rmarkdown::render(
  '${RMD}',
  output_dir='${OUTDIR}',
  output_file='data_normalization.html',
  params = list(
    filepeaks         = '${FILEPEAKS}',
    fileheaders       = '${FILEHEADERS}',
    outres            = '${OUTDIR}',
    outimage          = paste0('${OUTDIR}', '/img/'),
    fromcol           = '${FROMCOL}',
    outname           = '${OUTNAME}',
    metadata          = '${META}',
    features          = 'genes',
    metadata_names    = '${METADATA_NAMES}',
    colored_metadata  = '${COLORED_METADATA}',
    labsize           = ${LABSIZE},
    norm              = '${NORM}',
    sep               = '${SEP}'
  )
)"
