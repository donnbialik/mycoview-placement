#!/bin/bash
# Keep the Mac's job worker up to date with main, by itself. install_worker_mac.sh runs this every 15 minutes
# (launchd com.mycoview.placement-update; MYCOVIEW_UPDATE_MINUTES changes it); run it by hand any time:
#
#   bash ~/mycoview/mycoview-placement/scripts/update_worker_mac.sh
#
# What it does, and what it refuses to do:
#   1. Fetches main from GitHub. Nothing new -> stops.
#   2. Stops if this copy has changes of its own (someone edited files here): it never throws local work away.
#   3. Stops if the update changes the bioinformatics programs (docker/environment-macos.yml): that needs
#      scripts/setup_mac.sh, run by a person, because it can take a while and may need answers.
#   4. Waits for a running job to finish (up to 3 hours), so no job is cut off.
#   5. Moves to the new main, reinstalls the package, and checks the worker (sign-in and programs). If the check
#      fails, it goes back to the version it had and restarts that, so the worker is never left broken.
#   6. Restarts the worker so it runs the new code and the new reference trees.
# Every run is logged in ~/mycoview/logs/update.log.
set -uo pipefail

ROOT="${MYCOVIEW_HOME:-$HOME/mycoview}"
REPO="$ROOT/mycoview-placement"
ENV="$ROOT/mamba/envs/mycoview"
LABEL="com.mycoview.placement-worker"
DOMAIN="gui/$(id -u)"
BUSY="$ROOT/jobs/current.json"        # the worker writes this while a job runs (worker.py)
export PATH="$ENV/bin:/usr/bin:/bin:/usr/sbin:/sbin"

say() { printf '%s %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*"; }

cd "$REPO" || { say "no copy of the repository at $REPO; run setup_mac.sh"; exit 1; }
git fetch -q origin main || { say "could not reach GitHub; will try again at the next check"; exit 0; }
OLD=$(git rev-parse HEAD)
NEW=$(git rev-parse origin/main)
if [ "$OLD" = "$NEW" ]; then
  # checked every few minutes, so "nothing new" is only written when a person runs this (keeps the log short)
  [ -t 1 ] && say "up to date ($(git log -1 --format='%h %s' | cut -c1-80))"
  exit 0
fi
if [ -n "$(git status --porcelain --untracked-files=no)" ]; then
  say "NOT updated: this copy has local changes (git status in $REPO); commit or discard them, then run this again"; exit 1
fi
if [ "$(git branch --show-current)" != "main" ]; then
  say "NOT updated: this copy is on branch $(git branch --show-current), not main"; exit 1
fi
if ! git merge-base --is-ancestor "$OLD" "$NEW"; then
  say "NOT updated: main on GitHub does not continue from this copy (history was rewritten?); needs a person"; exit 1
fi
if ! git diff --quiet "$OLD" "$NEW" -- docker/environment-macos.yml scripts/setup_mac.sh; then
  say "NOT updated: the new version changes the programs (docker/environment-macos.yml or setup_mac.sh); run: bash $REPO/scripts/setup_mac.sh, then bash $REPO/scripts/install_worker_mac.sh"; exit 1
fi

waited=0
while [ -f "$BUSY" ] && [ $waited -lt 10800 ]; do
  [ $waited -eq 0 ] && say "a job is running; waiting for it to finish"
  sleep 60; waited=$((waited + 60))
done
[ -f "$BUSY" ] && { say "NOT updated: a job has been running for 3 hours; will try again at the next check"; exit 0; }

restart() {
  launchctl kickstart -k "$DOMAIN/$LABEL" >/dev/null 2>&1 || say "note: the worker is not installed as a background job here (install_worker_mac.sh)"
}
say "updating $(git rev-parse --short "$OLD") -> $(git rev-parse --short "$NEW") ($(git rev-list --count "$OLD..$NEW") commits)"
git merge -q --ff-only "$NEW" || { say "NOT updated: could not move to the new version"; exit 1; }
if python -m pip install -q -e "$REPO[dev]" && mycoview-placement worker --check >/dev/null; then
  restart
  say "updated to $(mycoview-placement version 2>/dev/null | head -1); worker restarted"
  if ! git diff --quiet "$OLD" "$NEW" -- scripts/install_worker_mac.sh; then
    say "note: install_worker_mac.sh changed; run it once by hand to pick up its changes"
  fi
else
  say "the new version failed its check; going back to $(git rev-parse --short "$OLD")"
  git reset -q --hard "$OLD" && python -m pip install -q -e "$REPO[dev]"
  restart
  say "back on $(git rev-parse --short "$OLD"); worker restarted. See what failed: mycoview-placement worker --check"
  exit 1
fi
