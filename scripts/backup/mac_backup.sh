#!/bin/bash
# MycoView backups on the Mac Studio. See docs/backups.md for the whole plan.
#
#   bash mac_backup.sh            # nightly copy: GitHub -> this Mac -> Google Drive folder
#   bash mac_backup.sh --check    # monthly check: do GitHub, the Mac, Google Drive and Zenodo agree?
#
# Needs only git and curl (both come with macOS). Uses no passwords: the repository is public,
# so it reads it over HTTPS, and Google Drive is reached through the Google Drive desktop app's
# folder. launchd runs it (scripts/backup/install_backup_mac.sh sets that up).
set -uo pipefail

REPO_URL="https://github.com/donnbialik/mycoview-placement.git"
API="https://api.github.com/repos/donnbialik/mycoview-placement"
BACKUP="${MYCOVIEW_BACKUP_HOME:-$HOME/mycoview-backup}"
MIRROR="$BACKUP/mycoview-placement.git"     # every branch and tag, exactly as on GitHub
WORK="$BACKUP/mycoview-placement"           # ordinary folder of the main branch, to browse
LOG="$BACKUP/backup.log"
HISTORY="$BACKUP/history.tsv"               # date, main commit: one line per night
DRIVE_SUB="MycoView backups"
mkdir -p "$BACKUP"
export PATH="/usr/bin:/bin:/usr/sbin:/sbin:/opt/homebrew/bin:$PATH"

log()    { printf '%s  %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*" | tee -a "$LOG"; }
notify() { /usr/bin/osascript -e "display notification \"$1\" with title \"MycoView backup\"" >/dev/null 2>&1 || true; }
fail()   { log "FAILED: $*"; notify "Backup problem: $*"; exit 1; }

# Read one value from JSON on stdin (plutil comes with macOS; python3 elsewhere).
json_get() {
  if command -v plutil >/dev/null 2>&1; then plutil -extract "$1" raw -o - - 2>/dev/null
  else python3 -c 'import json,sys
v=json.load(sys.stdin)
for k in sys.argv[1].split("."): v=v.get(k,"") if isinstance(v,dict) else ""
print(v)' "$1" 2>/dev/null; fi
}

# The Google Drive desktop app's "My Drive" folder (empty if the app is not installed or signed in).
drive_dir() {
  local d
  for d in "$HOME"/Library/CloudStorage/GoogleDrive-*/"My Drive"; do
    [[ -d "$d" ]] && { printf '%s/%s' "$d" "$DRIVE_SUB"; return; }
  done
}

nightly() {
  log "Start nightly copy"
  # 1. GitHub -> Mac. A bare mirror keeps every branch and tag (including unmerged work such as
  #    the Pluteus tree branch). No pruning: a branch deleted on GitHub stays here.
  if [[ ! -d "$MIRROR" ]]; then
    git clone --quiet --bare "$REPO_URL" "$MIRROR" || fail "could not copy from GitHub"
  fi
  git -C "$MIRROR" fetch --quiet "$REPO_URL" '+refs/heads/*:refs/heads/*' '+refs/tags/*:refs/tags/*' \
    || fail "could not fetch from GitHub (is the Mac online?)"
  local main; main=$(git -C "$MIRROR" rev-parse refs/heads/main) || fail "no main branch in the copy"
  # Check the copy is whole (every file readable, every hash right).
  git -C "$MIRROR" fsck --no-progress --no-dangling >/dev/null 2>&1 || fail "the copy on this Mac failed git fsck"

  # 2. A plain folder of main, for looking at files in Finder.
  if [[ ! -d "$WORK/.git" ]]; then git clone --quiet "$MIRROR" "$WORK" || fail "could not make the browse folder"; fi
  git -C "$WORK" fetch --quiet origin && git -C "$WORK" reset --quiet --hard origin/main \
    || log "note: the browse folder could not be refreshed (the mirror is still fine)"

  printf '%s\t%s\n' "$(date '+%Y-%m-%d')" "$main" >> "$HISTORY"
  log "Mac copy is at main $main ($(git -C "$MIRROR" for-each-ref refs/heads | wc -l | tr -d ' ') branches)"

  # 3. Mac -> Google Drive: one file (a git bundle) holding every branch and tag.
  local dd; dd=$(drive_dir)
  if [[ -z "$dd" ]]; then
    log "Google Drive desktop app not found: skipped the Drive copy"; notify "Google Drive app not found; Drive copy skipped"; return 0
  fi
  mkdir -p "$dd/monthly" || fail "could not make $dd"
  local tmp="$BACKUP/mycoview-placement-latest.bundle.tmp"
  git -C "$MIRROR" bundle create --quiet "$tmp" --branches --tags 2>>"$LOG" || fail "could not make the bundle"
  git -C "$MIRROR" bundle verify --quiet "$tmp" >/dev/null 2>&1 || fail "the bundle did not verify"
  cp "$tmp" "$dd/mycoview-placement-latest.bundle" || fail "could not write to Google Drive folder"
  # Keep one dated copy per month for good (about 10 MB each).
  local monthly="$dd/monthly/mycoview-placement-$(date '+%Y-%m').bundle"
  [[ -f "$monthly" ]] || cp "$tmp" "$monthly"
  rm -f "$tmp"
  printf 'updated\t%s\nmain\t%s\nfrom\t%s\n' "$(date '+%Y-%m-%d %H:%M:%S %Z')" "$main" "$(hostname -s)" > "$dd/LAST-BACKUP.txt"
  log "Google Drive copy written: $dd"
  log "Done"
}

check() {
  local report="$BACKUP/check-$(date '+%Y-%m').txt" problems=0
  out() { printf '%s\n' "$*" | tee -a "$report"; }
  : > "$report"
  out "MycoView backup check, $(date '+%Y-%m-%d %H:%M %Z')"
  out ""
  local gh mac drv
  gh=$(git ls-remote "$REPO_URL" refs/heads/main | cut -f1)
  [[ -n "$gh" ]] || { out "GitHub:        could not reach it"; problems=$((problems+1)); }
  [[ -n "$gh" ]] && out "GitHub:        main = $gh"

  mac=$(git -C "$MIRROR" rev-parse refs/heads/main 2>/dev/null)
  if [[ "$mac" == "$gh" && -n "$gh" ]]; then out "Mac Studio:    matches ($MIRROR)"
  else out "Mac Studio:    DOES NOT MATCH (has ${mac:-nothing})"; problems=$((problems+1)); fi
  git -C "$MIRROR" fsck --no-progress --no-dangling >/dev/null 2>&1 || { out "Mac Studio:    git fsck FAILED"; problems=$((problems+1)); }

  local dd; dd=$(drive_dir)
  if [[ -n "$dd" && -f "$dd/mycoview-placement-latest.bundle" ]]; then
    drv=$(git bundle list-heads "$dd/mycoview-placement-latest.bundle" refs/heads/main 2>/dev/null | cut -d' ' -f1)
    if [[ "$drv" == "$gh" && -n "$gh" ]]; then out "Google Drive:  matches ($dd)"
    else out "Google Drive:  DOES NOT MATCH (has ${drv:-nothing readable})"; problems=$((problems+1)); fi
  else out "Google Drive:  no copy found (is the Google Drive app installed and signed in?)"; problems=$((problems+1)); fi

  # Zenodo keeps a snapshot of each GitHub release. Check the newest release is there.
  local tag concept zver
  tag=$(curl -fsS "$API/releases/latest" 2>/dev/null | json_get tag_name)
  concept=$(cat "$WORK/scripts/backup/zenodo_concept_id.txt" 2>/dev/null | tr -d '[:space:]')
  if [[ -z "$tag" ]]; then out "Zenodo:        no GitHub release yet"; problems=$((problems+1))
  elif [[ -z "$concept" ]]; then out "Zenodo:        record number not filled in yet (scripts/backup/zenodo_concept_id.txt)"; problems=$((problems+1))
  else
    zver=$(curl -fsSL "https://zenodo.org/api/records/$concept/versions/latest" 2>/dev/null | json_get metadata.version)
    if [[ "$zver" == "$tag" ]]; then out "Zenodo:        has the newest release ($tag)"
    else out "Zenodo:        newest release is $tag but Zenodo's newest is ${zver:-unreadable}"; problems=$((problems+1)); fi
    local behind; behind=$(git -C "$MIRROR" rev-list --count "refs/tags/$tag..refs/heads/main" 2>/dev/null || echo "?")
    out "               (main has $behind commit(s) since that release; the next monthly release will catch them)"
  fi
  out ""
  if (( problems == 0 )); then out "All copies match."; notify "Monthly check: all copies match"
  else out "$problems problem(s). See docs/backups.md, 'If the check finds a problem'."; notify "Monthly check found $problems problem(s): see $report"; fi
  [[ -n "$dd" && -d "$dd" ]] && cp "$report" "$dd/" 2>/dev/null
  log "Monthly check: $problems problem(s); report $report"
  return 0
}

case "${1:-}" in
  --check) check ;;
  "")      nightly ;;
  *) echo "usage: bash mac_backup.sh [--check]"; exit 2 ;;
esac
