#!/bin/bash
# Add the newest Zenodo snapshot's DOI to docs/zenodo-dois.tsv, and commit it to main.
# Run by .github/workflows/monthly-release.yml; see docs/backups.md.
#
#   bash scripts/backup/record_zenodo_doi.sh              # record Zenodo's newest version if it is missing
#   bash scripts/backup/record_zenodo_doi.sh <tag>        # first wait (up to 30 min) until Zenodo has <tag>
#
# Needs curl, jq and git, and push rights (the workflow's GITHUB_TOKEN). Exit 1 if Zenodo never got <tag>.
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
LOG="docs/zenodo-dois.tsv"
concept=$(tr -d '[:space:]' < scripts/backup/zenodo_concept_id.txt)
want="${1:-}"

latest() { curl -fsSL "https://zenodo.org/api/records/$concept/versions/latest"; }

json=$(latest)
if [[ -n "$want" ]]; then
  for i in $(seq 1 30); do
    [[ "$(jq -r '.metadata.version // empty' <<<"$json")" == "$want" ]] && break
    echo "Zenodo does not have $want yet; waiting a minute ($i/30)"; sleep 60; json=$(latest)
  done
fi
tag=$(jq -r '.metadata.version // empty' <<<"$json")
doi=$(jq -r '.doi // .pids.doi.identifier // empty' <<<"$json")
url=$(jq -r '.links.self_html // .links.html // empty' <<<"$json")
date=$(jq -r '.metadata.publication_date // empty' <<<"$json")
[[ -n "$tag" && -n "$doi" ]] || { echo "::error::Could not read Zenodo's newest version"; exit 1; }
if [[ -n "$want" && "$tag" != "$want" ]]; then echo "::error::Zenodo still does not have $want after 30 minutes (newest: $tag)"; exit 1; fi

if cut -f2 "$LOG" | grep -qx "$tag"; then echo "$tag ($doi) is already in $LOG"; exit 0; fi
commit=$(git rev-list -n1 "refs/tags/$tag" 2>/dev/null || echo "")
printf '%s\t%s\t%s\t%s\t%s\n' "$date" "$tag" "$doi" "$url" "$commit" >> "$LOG"
echo "Recorded $tag -> $doi"
git config user.name "github-actions[bot]"
git config user.email "41898282+github-actions[bot]@users.noreply.github.com"
git add "$LOG"
git commit -q -m "Record Zenodo DOI for $tag: $doi"
git pull -q --rebase origin main
git push -q origin HEAD:main
