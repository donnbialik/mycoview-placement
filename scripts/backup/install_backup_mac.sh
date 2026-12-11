#!/bin/bash
# Set the Mac Studio to back up the MycoView repository by itself (macOS launchd):
#   every night at 3:30   -> scripts/backup/mac_backup.sh           (GitHub -> Mac -> Google Drive)
#   the 1st of each month -> scripts/backup/mac_backup.sh --check   (do all copies match?)
# If the Mac is asleep at that time, macOS runs the job when it wakes.
#
#   bash install_backup_mac.sh            # install or update, then run the nightly copy once
#   bash install_backup_mac.sh --status   # is it installed? last log lines
#   bash install_backup_mac.sh --stop     # remove both jobs (the copies stay)
set -euo pipefail

BACKUP="${MYCOVIEW_BACKUP_HOME:-$HOME/mycoview-backup}"
BIN="$BACKUP/bin"                       # the script is copied here so it does not depend on another folder
AGENTS="$HOME/Library/LaunchAgents"
DOMAIN="gui/$(id -u)"
NIGHTLY="com.mycoview.backup-nightly"
MONTHLY="com.mycoview.backup-check"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

case "${1:-}" in
  --status)
    for l in "$NIGHTLY" "$MONTHLY"; do
      if launchctl print "$DOMAIN/$l" >/dev/null 2>&1; then echo "$l: installed"; launchctl print "$DOMAIN/$l" | grep -E '^\s*(state|last exit code)' || true
      else echo "$l: not installed"; fi
    done
    [[ -f "$BACKUP/backup.log" ]] && { echo; tail -n 15 "$BACKUP/backup.log"; }
    exit 0 ;;
  --stop)
    for l in "$NIGHTLY" "$MONTHLY"; do launchctl bootout "$DOMAIN/$l" 2>/dev/null || true; rm -f "$AGENTS/$l.plist"; done
    echo "Removed both jobs. The copies in $BACKUP and in Google Drive are untouched."; exit 0 ;;
esac

mkdir -p "$BIN" "$AGENTS"
if [[ -f "$HERE/mac_backup.sh" ]]; then cp "$HERE/mac_backup.sh" "$BIN/mac_backup.sh"
else curl -fsSL https://raw.githubusercontent.com/donnbialik/mycoview-placement/main/scripts/backup/mac_backup.sh -o "$BIN/mac_backup.sh"; fi
chmod 755 "$BIN/mac_backup.sh"

write_plist() {  # label, extra-argument-or-empty, calendar-dict
  local args="<string>/bin/bash</string><string>$BIN/mac_backup.sh</string>"
  [[ -n "$2" ]] && args="$args<string>$2</string>"
  cat > "$AGENTS/$1.plist" <<PLIST
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0">
<dict>
  <key>Label</key><string>$1</string>
  <key>ProgramArguments</key><array>$args</array>
  <key>StartCalendarInterval</key>$3
  <key>StandardOutPath</key><string>$BACKUP/launchd.out.log</string>
  <key>StandardErrorPath</key><string>$BACKUP/launchd.err.log</string>
  <key>ProcessType</key><string>Background</string>
</dict>
</plist>
PLIST
  launchctl bootout "$DOMAIN/$1" 2>/dev/null || true
  # launchd sometimes needs a moment after bootout ("Bootstrap failed: 5"); try a few times.
  for i in 1 2 3 4 5; do launchctl bootstrap "$DOMAIN" "$AGENTS/$1.plist" 2>/dev/null && return 0; sleep 2; done
  echo "Could not start $1 with launchd. Run this script again."; exit 1
}

write_plist "$NIGHTLY" "" "<dict><key>Hour</key><integer>3</integer><key>Minute</key><integer>30</integer></dict>"
write_plist "$MONTHLY" "--check" "<dict><key>Day</key><integer>1</integer><key>Hour</key><integer>9</integer><key>Minute</key><integer>0</integer></dict>"
echo "Installed: nightly copy at 3:30, monthly check on the 1st at 9:00."
echo "Running the nightly copy once now..."
/bin/bash "$BIN/mac_backup.sh"
