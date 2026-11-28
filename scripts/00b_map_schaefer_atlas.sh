#!/usr/bin/env bash
# =============================================================================
# 00b  Map the Schaefer 400-parcel, 7-network atlas onto every scan
#
# For every scan folder used by the pipeline (participants.csv; baseline and
# the 2-, 6- and 12-month visits; the same folder rule as steps 00 and 01),
# maps the Schaefer 2018 fsaverage annotation onto that scan's own surface
# with FreeSurfer's mri_surf2surf:
#
#   mri_surf2surf --srcsubject fsaverage --trgsubject <scan folder> --hemi <lh|rh>
#                 --sval-annot Schaefer2018_400Parcels_7Networks_order
#                 --tval <scan folder>/label/<lh|rh>.Schaefer400_7Networks.annot
#
# Step 01 reads these <hemi>.Schaefer400_7Networks.annot files.
#
# Where fsaverage must be: mri_surf2surf finds both the source subject
# (fsaverage) and the target subject in $SUBJECTS_DIR, which this script sets
# to the FreeSurfer longitudinal folder. So the longitudinal folder must
# contain fsaverage/label/?h.Schaefer2018_400Parcels_7Networks_order.annot
# (a copy of fsaverage or a symbolic link to $FREESURFER_HOME/subjects/fsaverage,
# with the two annotation files in its label folder). The annotations are in
# the CBIG repository: stable_projects/brain_parcellation/Schaefer2018_LocalGlobal/
# Parcellations/FreeSurfer5.3/fsaverage/label/. The script records the SHA-256
# of the annotation files it used, so the exact atlas version is documented.
#
# Requirements: FreeSurfer (tested with 7.4.1) set up
# in the shell (mri_surf2surf on the PATH), longitudinal recon-all finished.
#
# Usage (from the repository root):
#   bash scripts/00b_map_schaefer_atlas.sh --freesurfer-dir /path/to/freesurfer_longitudinal_output
# Options:
#   --participants FILE   participant list (default config/participants.csv)
#   --log-dir DIR         where the log is written (default outputs/00b_atlas)
#   --overwrite           re-map scans that already have the annotation
#                         (default: skip them)
#   --dry-run             list what would be done, without running FreeSurfer
#
# Outputs:
#   <scan folder>/label/?h.Schaefer400_7Networks.annot   (inside the FreeSurfer folder)
#   <log-dir>/atlas_mapping_log.txt                       (full mri_surf2surf output)
#   <log-dir>/atlas_mapping_summary.csv                   (one row per scan x hemisphere)
#   <log-dir>/atlas_provenance.txt                        (FreeSurfer version, annotation SHA-256)
#
# Exit status: 1 if any mapping failed (the failed scans are listed at the end).
# =============================================================================
set -uo pipefail

ANNOT_NAME="Schaefer2018_400Parcels_7Networks_order"   # source annotation on fsaverage
OUT_NAME="Schaefer400_7Networks"                       # name step 01 reads
SUFFIXES=("BASE" "02" "06" "12")

FS_DIR=""
PARTICIPANTS="config/participants.csv"
LOG_DIR="outputs/00b_atlas"
OVERWRITE=0
DRY_RUN=0

usage() { sed -n '2,52p' "$0" | sed 's/^# \{0,1\}//'; }
while [ $# -gt 0 ]; do
  case "$1" in
    --freesurfer-dir) FS_DIR="${2:-}"; shift 2 ;;
    --participants)   PARTICIPANTS="${2:-}"; shift 2 ;;
    --log-dir)        LOG_DIR="${2:-}"; shift 2 ;;
    --overwrite)      OVERWRITE=1; shift ;;
    --dry-run)        DRY_RUN=1; shift ;;
    -h|--help)        usage; exit 0 ;;
    *) echo "Unknown option: $1 (see --help)" >&2; exit 2 ;;
  esac
done

die() { echo "ERROR: $*" >&2; exit 1; }
[ -n "$FS_DIR" ] || die "--freesurfer-dir is required (the FreeSurfer longitudinal output folder)."
FS_DIR="${FS_DIR%/}"
[ -d "$FS_DIR" ] || die "FreeSurfer folder not found: $FS_DIR"
FS_DIR=$(cd "$FS_DIR" && pwd)   # absolute path for SUBJECTS_DIR
[ -f "$PARTICIPANTS" ] || die "Participant list not found: $PARTICIPANTS"
if [ "$DRY_RUN" -eq 0 ]; then
  command -v mri_surf2surf > /dev/null 2>&1 || die "mri_surf2surf not found: set up FreeSurfer in this shell first."
fi

# fsaverage with the annotations must be inside the FreeSurfer folder (see header).
for hemi in lh rh; do
  f="$FS_DIR/fsaverage/label/${hemi}.${ANNOT_NAME}.annot"
  [ -f "$f" ] || die "Missing $f
mri_surf2surf looks for fsaverage in the FreeSurfer folder (SUBJECTS_DIR), not in
\$FREESURFER_HOME/subjects. Copy or link fsaverage there, with the two annotation files
from the CBIG repository in its label folder (see the header of this script)."
done

mkdir -p "$LOG_DIR" || die "Cannot create $LOG_DIR"
LOG="$LOG_DIR/atlas_mapping_log.txt"
SUMMARY="$LOG_DIR/atlas_mapping_summary.csv"
PROV="$LOG_DIR/atlas_provenance.txt"

sha() { if command -v sha256sum > /dev/null 2>&1; then sha256sum "$1" | cut -d' ' -f1; else shasum -a 256 "$1" | cut -d' ' -f1; fi; }
{
  echo "Schaefer atlas mapping: $(date)"
  echo "FreeSurfer folder (SUBJECTS_DIR): $FS_DIR"
  echo "FREESURFER_HOME: ${FREESURFER_HOME:-not set}"
  if [ -n "${FREESURFER_HOME:-}" ] && [ -f "$FREESURFER_HOME/build-stamp.txt" ]; then
    echo "FreeSurfer build: $(cat "$FREESURFER_HOME/build-stamp.txt")"
  fi
  if [ "$DRY_RUN" -eq 0 ]; then echo "mri_surf2surf: $(command -v mri_surf2surf)"; fi
  echo "Source annotation: $ANNOT_NAME"
  for hemi in lh rh; do
    f="$FS_DIR/fsaverage/label/${hemi}.${ANNOT_NAME}.annot"
    echo "  $hemi: $(sha "$f")  (fsaverage/label/${hemi}.${ANNOT_NAME}.annot)"
  done
  echo "Output annotation name: ?h.${OUT_NAME}.annot"
} > "$PROV"
cp "$PROV" "$LOG"
echo "" >> "$LOG"
echo "scan_folder,hemisphere,status" > "$SUMMARY"

# ---- participants.csv: columns subject, group, ses_prefix (any order) -------
header=$(head -n 1 "$PARTICIPANTS" | tr -d '\r')
col_index() { echo "$header" | tr ',' '\n' | grep -nx "$1" | cut -d: -f1; }
c_sub=$(col_index subject); c_pre=$(col_index ses_prefix)
[ -n "$c_sub" ] && [ -n "$c_pre" ] || die "participants file needs columns subject and ses_prefix"

n_done=0; n_skip=0; n_fail=0; n_absent=0
failed=()
while IFS= read -r line || [ -n "$line" ]; do
  line=$(echo "$line" | tr -d '\r')
  [ -z "$line" ] && continue
  sub=$(echo "$line" | cut -d, -f"$c_sub")
  prefix=$(echo "$line" | cut -d, -f"$c_pre")
  [ -n "$sub" ] && [ -n "$prefix" ] || die "Empty subject or ses_prefix in: $line"
  for suffix in "${SUFFIXES[@]}"; do
    if [ "$suffix" = "BASE" ]; then ses="ses-BASE"; else ses="ses-${prefix}${suffix}"; fi
    folder="${sub}_${ses}.long.${sub}"
    if [ ! -d "$FS_DIR/$folder" ]; then
      echo "ABSENT: $folder (no such scan folder; visit not acquired or not processed)" >> "$LOG"
      echo "$folder,,absent" >> "$SUMMARY"
      n_absent=$((n_absent + 1))
      continue
    fi
    for hemi in lh rh; do
      out="$FS_DIR/$folder/label/${hemi}.${OUT_NAME}.annot"
      if [ -f "$out" ] && [ "$OVERWRITE" -eq 0 ]; then
        echo "SKIP: $folder $hemi (annotation exists)" >> "$LOG"
        echo "$folder,$hemi,existing" >> "$SUMMARY"
        n_skip=$((n_skip + 1))
        continue
      fi
      if [ "$DRY_RUN" -eq 1 ]; then
        echo "WOULD MAP: $folder $hemi" | tee -a "$LOG"
        echo "$folder,$hemi,dry_run" >> "$SUMMARY"
        continue
      fi
      echo "Mapping: $folder $hemi"
      echo "=== $folder $hemi ===" >> "$LOG"
      if SUBJECTS_DIR="$FS_DIR" mri_surf2surf \
           --srcsubject fsaverage \
           --trgsubject "$folder" \
           --hemi "$hemi" \
           --sval-annot "$ANNOT_NAME" \
           --tval "$out" >> "$LOG" 2>&1 && [ -s "$out" ]; then
        echo "$folder,$hemi,mapped" >> "$SUMMARY"
        n_done=$((n_done + 1))
      else
        echo "FAILED: $folder $hemi" | tee -a "$LOG" >&2
        echo "$folder,$hemi,FAILED" >> "$SUMMARY"
        failed+=("$folder $hemi")
        n_fail=$((n_fail + 1))
      fi
    done
  done
done < <(tail -n +2 "$PARTICIPANTS")

{
  echo ""
  echo "Finished: $(date)"
  echo "Mapped: $n_done | Already present (skipped): $n_skip | Failed: $n_fail | Scan folders absent: $n_absent"
} | tee -a "$LOG"
echo "Log: $LOG"
echo "Summary: $SUMMARY"
if [ "$n_fail" -gt 0 ]; then
  echo "ERROR: $n_fail mapping(s) failed:" >&2
  printf '  %s\n' "${failed[@]}" >&2
  exit 1
fi
