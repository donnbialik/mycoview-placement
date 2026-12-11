# Backups: how the trees are kept safe

Everything about the reference trees lives in this repository (see
[`reference-data/README.md`](../reference-data/README.md)). This page is about keeping that
repository safe if any one place fails: GitHub goes down, an account has trouble, a disk dies,
or someone deletes or overwrites something by mistake.

We follow the usual **3-2-1 rule**: at least three copies, on at least two kinds of storage,
with at least one somewhere else entirely. We have four.

| # | Where | What it holds | How it stays up to date | What it protects against |
| --- | --- | --- | --- | --- |
| 1 | **GitHub** (`donnbialik/mycoview-placement`) | The working copy: every branch, every version | We commit to it | It is the original |
| 2 | **Mac Studio**, `~/mycoview-backup/` | An exact copy of every branch and tag, plus a plain folder of `main` to browse | Every night at 3:30, by itself (launchd) | GitHub losing data, or the account being locked |
| 2b | **Time Machine** on an external drive: **not set up** (Donn chose to skip it for now, 2026-12-11) | Would hold the whole Mac, including copy 2, with hourly history | By itself, every hour | The Mac's own disk failing; getting back yesterday's version of a file |
| 3 | **Google Drive**, folder `MycoView backups` | `mycoview-placement-latest.bundle` (every branch and tag in one file), one dated bundle per month in `monthly/`, and `LAST-BACKUP.txt` | Written by the Mac every night, through the Google Drive desktop app | The house: fire, theft, both Mac and drive lost at once |
| 4 | **Zenodo** (CERN's free research archive) | A permanent snapshot of each GitHub release, each with its own DOI | A new release on the 1st of every month, if anything changed (GitHub Action), whose DOI is then added to `docs/zenodo-dois.tsv` by itself | Deletion or overwriting by mistake: Zenodo snapshots can never be edited. Also gives the trees a proper citation |

Nothing here needs a password stored anywhere. The repository is public, so the Mac reads it
over HTTPS; Google Drive is reached through the desktop app's folder; Zenodo pulls releases from
GitHub by itself once it is switched on.

**What is *not* backed up here:** work that is only on the Mac and not yet committed (for
example a run still going in `~/tmp`). The rule stays: commit it or lose it. Until Time Machine
is turned on, nothing else on the Mac (`~/tmp`, Desktop, Movies) has a backup.

## The monthly check

On the 1st of every month two checks run, and complain if anything is off:

- **On the Mac** (9:00): `scripts/backup/mac_backup.sh --check` compares the newest `main` on
  GitHub with the Mac copy and with the bundle in Google Drive, checks the Mac copy is whole
  (`git fsck`), and asks Zenodo whether it has the newest release. It shows a notification
  ("all copies match" or "N problems") and writes a short report to `~/mycoview-backup/check-YYYY-MM.txt`
  and to the Drive folder.
- **On GitHub** (the "Monthly snapshot release" action): checks Zenodo has the newest release,
  then makes the new release if `main` changed, waits for Zenodo to archive it (up to 30 minutes),
  and adds its date, tag, DOI, Zenodo link and commit to [`docs/zenodo-dois.tsv`](zenodo-dois.tsv)
  with a commit to `main` (`scripts/backup/record_zenodo_doi.sh`). That commit alone does not count
  as a change, so it never triggers a release by itself. If Zenodo is missing a release, the run
  fails and GitHub emails you.

### If the check finds a problem

- *Mac Studio does not match*: the nightly copy did not run. Look at the end of
  `~/mycoview-backup/backup.log`. Usually the Mac was off, or offline. Run it by hand:
  `bash ~/mycoview-backup/bin/mac_backup.sh`.
- *Google Drive does not match / no copy found*: is the Google Drive app running and signed in?
  (Its icon is in the menu bar.) Then run the nightly copy by hand, as above.
- *Zenodo does not have the newest release*: on zenodo.org go to your name → GitHub, check the
  switch next to `mycoview-placement` is still on, and look at the release's status there.
  Zenodo can be re-sent a release by editing and saving the release on GitHub.
- Anything else: ask Claude in the project; paste the report.

## Getting the data back

- **From the Mac copy:** `git clone ~/mycoview-backup/mycoview-placement.git restored`
- **From Google Drive:** download `mycoview-placement-latest.bundle` (or a monthly one), then
  `git clone mycoview-placement-latest.bundle restored`. A bundle is a whole repository in one
  file: every branch, every version.
- **From Zenodo:** open the record (<https://doi.org/10.5281/zenodo.25076804>, also at the top of the README), download the zip. Each Zenodo version is one release, so it has the files as they
  were on that date, without the git history.
- **To put it back on GitHub** (for example into a new empty repository):
  `cd restored && git push --mirror https://github.com/<owner>/<new-repo>.git`.

## One-time set-up (Donn)

### A. Zenodo (5 minutes)

1. Go to <https://zenodo.org> and click **Log in** → **Log in with GitHub**. Approve the access
   it asks for. (This makes a Zenodo account tied to your GitHub; no new password.)
2. Click your email address at the top right → **GitHub**.
3. If `donnbialik/mycoview-placement` is not listed, click **Sync now** and wait a few seconds.
4. Flip the switch next to `donnbialik/mycoview-placement` to **On**.
5. That's all. Tell Claude it is on; Claude makes the first release, and Zenodo archives it within
   a few minutes and gives it a DOI.

What Zenodo shows as title, author and description comes from `.zenodo.json` in this
repository. To add your ORCID or an affiliation, edit that file.

### B. Google Drive for desktop (10 minutes)

1. Download it from <https://www.google.com/drive/download/> and open the installer.
2. Sign in with your Google account when it asks.
3. When it offers a choice, **Stream files** is fine (it uses almost no disk space).
4. If macOS asks whether "bash" or "Terminal" may access files in Google Drive, click **Allow**.

The folder `MycoView backups` already exists in your My Drive (with a first snapshot zip of
`main`). The Mac writes to it every night from then on. Each bundle is about 10 MB, so a year of
monthly copies is about 120 MB of your 15 GB.

### C. Time Machine (optional, skipped for now; 5 minutes, then the first backup takes some hours)

For reference (2026-12-11): the Mac's home folder and apps are about 430 GB; "2025 Archive"
(APFS, 1 TB) had 643 GB free. A dedicated drive of 2 TB or more is the better long-term choice.

1. System Settings → General → **Time Machine** → **Add Backup Disk…**
2. Pick the drive, then **Set Up Disk…**. If it offers **Disk usage limit**, choose **Custom**
   and set a limit that leaves room for anything else on that drive.
3. If it says the disk must be **erased**, stop and choose **Cancel**. (An APFS drive should not
   need it; it adds its own backup volume next to your files.)
4. Leave "Back up automatically" on. The first backup runs overnight.

### D. The nightly copy (Claude does this through Remote Control)

`bash scripts/backup/install_backup_mac.sh` copies `mac_backup.sh` to `~/mycoview-backup/bin/`,
sets up the two launchd jobs (`com.mycoview.backup-nightly`, `com.mycoview.backup-check`) and runs
the nightly copy once. `--status` shows whether they are installed and the last log lines;
`--stop` removes them.

## Records

- Every snapshot's DOI, one row each: [`docs/zenodo-dois.tsv`](zenodo-dois.tsv). Filled in by the
  monthly action; if a row is ever missing, the next run adds it.

- Zenodo record number (the "concept" one, which always points to the newest version):
  `scripts/backup/zenodo_concept_id.txt` = 25076804, DOI
  [10.5281/zenodo.25076804](https://doi.org/10.5281/zenodo.25076804). Both checks read it.
  First snapshot: `snapshot-2026-12-11`, record 25076805, DOI
  [10.5281/zenodo.25076805](https://doi.org/10.5281/zenodo.25076805) (switched on and released 2026-12-11).
- `~/mycoview-backup/history.tsv` on the Mac: one line per night, date and `main` commit.
- Scheduled GitHub Actions stop by themselves after 60 days with no commits to the repository;
  GitHub emails a warning first. If that happens, open the Actions tab and re-enable it.
