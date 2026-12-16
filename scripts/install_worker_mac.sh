#!/bin/bash
# Install the MycoView job worker on the Mac (after scripts/setup_mac.sh).
# It asks for the Cloudflare service token, checks the connection, then sets the worker to start
# by itself whenever you are logged in, and to restart if it ever stops (macOS launchd). It also sets the worker
# to check GitHub for a new version every 15 minutes and update itself (scripts/update_worker_mac.sh; log in
# ~/mycoview/logs/update.log). MYCOVIEW_UPDATE_MINUTES=60 bash install_worker_mac.sh checks hourly instead.
#
#   bash ~/mycoview/mycoview-placement/scripts/install_worker_mac.sh            # install or update
#   bash ~/mycoview/mycoview-placement/scripts/install_worker_mac.sh --status   # is it running? last log lines
#   bash ~/mycoview/mycoview-placement/scripts/install_worker_mac.sh --stop     # stop it and remove the auto-start
#
# Run it with "bash <file>", not through a pipe, because it asks you to paste the token.
set -euo pipefail

ROOT="${MYCOVIEW_HOME:-$HOME/mycoview}"
ENV="$ROOT/mamba/envs/mycoview"
CONF="$ROOT/worker.env"
LABEL="com.mycoview.placement-worker"
PLIST="$HOME/Library/LaunchAgents/$LABEL.plist"
ULABEL="com.mycoview.placement-update"
UPDATE_MINUTES="${MYCOVIEW_UPDATE_MINUTES:-15}"   # how often to look for a new version (was once a night until 16 Dec 2026)
[[ "$UPDATE_MINUTES" =~ ^[0-9]+$ && "$UPDATE_MINUTES" -ge 5 ]] || { echo "MYCOVIEW_UPDATE_MINUTES must be a whole number, 5 or more"; exit 1; }
UPLIST="$HOME/Library/LaunchAgents/$ULABEL.plist"
LOG="$ROOT/logs/worker.log"
DOMAIN="gui/$(id -u)"

say() { printf '\n== %s\n' "$*"; }

case "${1:-}" in
  --status)
    if launchctl print "$DOMAIN/$LABEL" >/dev/null 2>&1; then
      echo "The worker is installed. launchd says:"; launchctl print "$DOMAIN/$LABEL" | grep -E '^\s*(state|pid|last exit code)' || true
    else
      echo "The worker is not installed."
    fi
    [[ -f "$LOG" ]] && { echo; echo "Last lines of $LOG:"; tail -n 20 "$LOG"; }
    if launchctl print "$DOMAIN/$ULABEL" >/dev/null 2>&1; then echo; echo "Self-update: on ($(launchctl print "$DOMAIN/$ULABEL" | grep -m1 -o 'run interval = [0-9]* seconds' || echo 'schedule unknown'))."; else echo; echo "Self-update: off."; fi
    [[ -f "$ROOT/logs/update.log" ]] && { echo "Last lines of $ROOT/logs/update.log:"; tail -n 5 "$ROOT/logs/update.log"; }
    exit 0 ;;
  --stop)
    launchctl bootout "$DOMAIN/$LABEL" 2>/dev/null || true
    launchctl bootout "$DOMAIN/$ULABEL" 2>/dev/null || true
    rm -f "$PLIST" "$UPLIST"
    echo "Stopped. Jobs will wait on the website until the worker is installed again."
    exit 0 ;;
esac

[[ -x "$ENV/bin/mycoview-placement" ]] || { echo "Run scripts/setup_mac.sh first (it installs the programs into $ROOT)."; exit 1; }
mkdir -p "$ROOT/logs" "$ROOT/jobs" "$HOME/Library/LaunchAgents"

say "1. The service token (the Mac's login to mycoview.com)"
if [[ -f "$CONF" ]] && grep -q '^CF_ACCESS_CLIENT_SECRET=.\+' "$CONF"; then
  echo "Already saved in $CONF. To replace it, delete that file and run this script again."
else
  echo "Paste the Client ID from the Cloudflare dashboard, then press Return:"
  read -r CID
  echo "Paste the Client Secret (it will not show as you paste), then press Return:"
  read -rs CSECRET; echo
  [[ "$CID" == *.access ]] || echo "Note: Client IDs usually end in .access; check you copied the Client ID, not the name."
  umask 077
  cat > "$CONF" <<EOF
# MycoView worker settings. Keep this file private (chmod 600); never put it in a repository.
CF_ACCESS_CLIENT_ID=$CID
CF_ACCESS_CLIENT_SECRET=$CSECRET
MYCOVIEW_URL=https://mycoview.com
MYCOVIEW_THREADS=4
EOF
  chmod 600 "$CONF"
  echo "Saved in $CONF (only your user can read it)."
fi

say "2. Checking the connection"
if ! "$ENV/bin/mycoview-placement" worker --check; then
  echo
  echo "The check did not pass yet. Fix what it says (usually a Cloudflare step), then run this script again."
  exit 1
fi

say "3. Starting the worker, and making it start by itself"
cat > "$PLIST" <<EOF
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0">
<dict>
  <key>Label</key><string>$LABEL</string>
  <key>ProgramArguments</key>
  <array><string>$ENV/bin/mycoview-placement</string><string>worker</string></array>
  <key>EnvironmentVariables</key>
  <dict>
    <key>PATH</key><string>$ENV/bin:/usr/bin:/bin:/usr/sbin:/sbin</string>
    <key>MYCOVIEW_HOME</key><string>$ROOT</string>
  </dict>
  <key>WorkingDirectory</key><string>$ROOT</string>
  <key>RunAtLoad</key><true/>
  <key>KeepAlive</key><true/>
  <key>ThrottleInterval</key><integer>60</integer>
  <key>ProcessType</key><string>Background</string>
  <key>StandardOutPath</key><string>$LOG</string>
  <key>StandardErrorPath</key><string>$LOG</string>
</dict>
</plist>
EOF
launchctl bootout "$DOMAIN/$LABEL" 2>/dev/null || true
# launchd unloads the old worker in the background; starting the new one too soon fails with
# "Bootstrap failed: 5: Input/output error". Wait until it is gone, then retry a few times.
for _ in 1 2 3 4 5 6 7 8 9 10; do
  launchctl print "$DOMAIN/$LABEL" >/dev/null 2>&1 || break
  sleep 1
done
started=no
for attempt in 1 2 3 4 5; do
  if launchctl bootstrap "$DOMAIN" "$PLIST" 2>/dev/null; then started=yes; break; fi
  sleep $((attempt * 2))
done
if [ "$started" != yes ]; then
  launchctl bootstrap "$DOMAIN" "$PLIST" || { echo "Could not start the worker. Wait a few seconds and run this script again."; exit 1; }
fi
sleep 3
tail -n 3 "$LOG" || true

say "4. Self-update (looks for a new version every $UPDATE_MINUTES minutes; waits for a running job, goes back if the new version fails its check)"
cat > "$UPLIST" <<EOF
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0">
<dict>
  <key>Label</key><string>$ULABEL</string>
  <key>ProgramArguments</key>
  <array><string>/bin/bash</string><string>$ROOT/mycoview-placement/scripts/update_worker_mac.sh</string></array>
  <key>EnvironmentVariables</key>
  <dict><key>MYCOVIEW_HOME</key><string>$ROOT</string></dict>
  <key>StartInterval</key><integer>$((UPDATE_MINUTES * 60))</integer>
  <key>ProcessType</key><string>Background</string>
  <key>StandardOutPath</key><string>$ROOT/logs/update.log</string>
  <key>StandardErrorPath</key><string>$ROOT/logs/update.log</string>
</dict>
</plist>
EOF
launchctl bootout "$DOMAIN/$ULABEL" 2>/dev/null || true
for _ in 1 2 3 4 5; do launchctl print "$DOMAIN/$ULABEL" >/dev/null 2>&1 || break; sleep 1; done
if ! launchctl bootstrap "$DOMAIN" "$UPLIST" 2>/dev/null; then
  sleep 3
  launchctl bootstrap "$DOMAIN" "$UPLIST" || echo "Could not turn on the self-update; the worker itself is running. Run this script again later."
fi
echo
echo "Done. The worker asks mycoview.com for jobs about once a minute, and looks for a new version every $UPDATE_MINUTES minutes."
echo "  Status and log:  bash $0 --status"
echo "  Stop it:         bash $0 --stop"
echo "It runs while you are logged in to this Mac. After a power cut the Mac must log in again (turn on"
echo "automatic login in System Settings > Users & Groups if you want it to resume by itself)."
