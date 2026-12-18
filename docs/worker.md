# Running website jobs on the Mac Studio

People paste sequences on mycoview.com/explorer/placement/. The Mac Studio collects those jobs,
works out the verdicts, and sends them back. This page sets that up once.

**How it works.** About once a minute the Mac asks the website "anything waiting?". If there is a
job, it runs it (genus check, placement on the tree, mPTP, ASAP, identity; under a minute for a few
sequences) and posts the result. The Mac only calls out: nothing on the internet can reach into it,
so no router ports and no tunnel are needed. It proves who it is with a **service token**, a
machine login made in Cloudflare (a Client ID, like a user name, and a Client Secret, like a password).

The worker is `mycoview-placement worker`. The same verdict can be run by hand with
`mycoview-placement run my.fasta --genus Clitocybula --out results/run1`, which writes `result.json`.

## Before you start

The Mac setup must be done: `bash ~/mycoview/mycoview-placement/scripts/setup_mac.sh` (see
[mac-setup.md](mac-setup.md)). At the end every program should say `ok`.

## Step A. Make the Mac's login in Cloudflare (5 minutes)

1. Go to dash.cloudflare.com and sign in. In the left menu choose **Zero Trust**.
2. Go to **Access controls → Service credentials → Service Tokens** and click **Create Service Token**.
3. Name it `mycoview-mac-studio`. For how long it lasts, pick **1 year** (or the longest offered) and put
   a reminder in your calendar a week before it runs out.
4. Click **Generate token**. The page shows a **Client ID** (ends in `.access`) and a **Client Secret**.
   The secret is shown only once. Leave this page open; you'll paste both on the Mac in step D.
   If you lose the secret, delete the token and make a new one.

## Step B. Let that login through to the website (5 minutes)

1. Still in Zero Trust, go to **Access controls → Applications**.
2. Open the application that protects the Explorer (the one covering `mycoview.com/explorer` and
   `mycoview.com/api/explorer`; it is the one that sends you the email code). Click **Edit** (or
   **Configure**), then the **Policies** tab.
3. Add a policy (**Add a policy** or **Create new policy**, depending on the screen):
   - Name: `Mac Studio worker`
   - Action: **Service Auth** (this matters: with "Allow", Cloudflare would ask the Mac for an email code)
   - Include: selector **Service Token**, value `mycoview-mac-studio`
4. Save the policy, make sure it is listed on the application, and save the application. Your own
   email policy stays as it is.

Cloudflare can't limit this policy to one path inside the application, and it doesn't need to: the
website itself only accepts the token on the worker addresses (`/api/explorer/worker/...`) and
refuses it everywhere else, and it refuses every other service token.

## Step C. Tell the website which login is the Mac (3 minutes)

1. In the main Cloudflare dashboard (leave Zero Trust), go to **Workers & Pages** →
   `mycogeeky-website` → **Settings** → **Variables and Secrets**.
2. Click **Add**. Type: **Text**. Name: `WORKER_CLIENT_ID`. Value: the **Client ID** from step A
   (not the secret). Do this for **Production**. Save.
3. Go to **Deployments**, open the latest production deployment, and choose **Retry deployment**,
   so the website picks up the new setting.

## Step D. Start the worker on the Mac (5 minutes)

1. Open Terminal on the Mac Studio and paste:

   ```
   bash ~/mycoview/mycoview-placement/scripts/install_worker_mac.sh
   ```

2. Paste the **Client ID** when asked, press Return; then paste the **Client Secret** (it won't show
   on screen), press Return. They are saved in `~/mycoview/worker.env`, readable only by your user.
3. The script checks the connection. When it says
   `ok: the service token gets through Cloudflare Access and the website accepts it`, it starts the
   worker and sets it to start by itself whenever you're logged in to the Mac.

If the check says "not yet", it says which step to look at:

| Message | What to fix |
| --- | --- |
| Cloudflare Access did not let the service token through | Step B (policy action must be Service Auth, include the right token), or the ID/secret were not copied exactly: delete `~/mycoview/worker.env` and run the script again |
| The website does not know this computer yet | Step C, including the Retry deployment |
| The website refused this token | `WORKER_CLIENT_ID` (step C) doesn't match the Client ID on the Mac |
| programs not found | Run `setup_mac.sh` again and send over the last 30 lines |

## Step E. Try it

On mycoview.com/explorer/placement/, submit a job with genus Clitocybula and the three demo
sequences from `examples/worker_demo/sequences.fasta`. Within a minute or two it should show
**done** with: two "Matches a known species" (*C. lacerata*, *C. flavoaurantia*) and one "Cannot tell
yet" (a *Gerronema* sample, which lands among the neighbouring genera). The expected result is in
`examples/worker_demo/result.json`.

## Day to day

- **Status and recent log:** `bash ~/mycoview/mycoview-placement/scripts/install_worker_mac.sh --status`
- **Stop it:** `... install_worker_mac.sh --stop` (jobs wait on the website until it's started again)
- **Updates happen by themselves:** every 15 minutes the Mac fetches `main` from GitHub and, if there is anything
  new, waits for a running job to finish, updates, checks the worker (sign-in and programs) and restarts it
  (`scripts/update_worker_mac.sh`; log in `~/mycoview/logs/update.log`). If the new version fails its check it goes
  back to the old one. It does not update itself when the new version changes the bioinformatics programs
  (`docker/environment-macos.yml`) or when someone changed files in `~/mycoview/mycoview-placement`: the log says
  so, and then you run `setup_mac.sh` and `install_worker_mac.sh` by hand, as before. To update right away:
  `bash ~/mycoview/mycoview-placement/scripts/update_worker_mac.sh`. To check less often, reinstall with
  `MYCOVIEW_UPDATE_MINUTES=60 bash ~/mycoview/mycoview-placement/scripts/install_worker_mac.sh` (until 16 Dec 2026 it
  checked once a night, at 4:10).
- **Saved downloads (engine 0.17.2):** when no curated tree fits, the worker downloads the genus from GenBank and
  iNaturalist. It now keeps each genus's download in `~/mycoview/cache/fetch/` and the ITSx cut of each sequence in
  `~/mycoview/cache/itsx/`. The next job in that genus fetches only the records added or changed since, and runs ITSx
  only on sequences it hasn't cut before. If the counts don't add up (records withdrawn) or the copy is more than 14
  days old, it downloads the whole genus again. Each result says when its saved copy was first downloaded. Deleting the
  folder is always safe (the next job downloads again); `MYCOVIEW_FETCH_CACHE=off` in worker.env switches it off.
- **Saved trees** (engine 0.21.1): each on-the-fly or broad tree is also saved in `~/mycoview/cache/trees/`, under a
  fingerprint of everything that goes into it (the reference files byte for byte, the outgroup, genus.json, the
  tree-building code, the thread count and every program's version). A later job whose fingerprint matches copies
  that tree in instead of building it again (about 20 minutes saved); IQ-TREE runs with a fixed seed, so it is the
  tree a new build would make, and the result says it was reused. This mostly helps a job run again ("Run this
  again" on the website) before new records reach the references. The newest 100 are kept; deleting the folder is
  always safe, and `MYCOVIEW_FETCH_CACHE=off` switches this off too.
- **Wanted genera:** when a job has sequences from a genus with no reference tree, the worker adds a line to
  `~/mycoview/wanted_genera.tsv` (date, job, genus, number of sequences). It shows which genus to build next.
- **Each job's files** (the job, every program's output, the result) are kept in
  `~/mycoview/jobs/job-<number>/`; the newest 100 are kept.
- **Rebuilds** ("Rebuild my version" on the tree page): when no placement job is waiting, the worker asks for a
  rebuild of someone's own version of a reviewer tree. It downloads the tree file (which carries the alignment), keeps
  the rows of the tips the person kept, removes the columns that are now empty, trims ITS trees with trimAl
  -gappyout as the master tree was, and runs IQ-TREE 3 (ModelFinder, 1000 UFBoot and SH-aLRT, the person's outgroup).
  Nothing is aligned again. Files in `~/mycoview/jobs/rebuild-<number>/` (`rebuild.log`, `rebuild.iqtree`,
  `result.json`). A few hundred ITS tips take minutes; a six-locus tree can take an hour or more. By hand:
  `mycoview-placement rebuild --job job.json --tree tree.json --out folder`. A website without rebuilds answers
  "no such endpoint" and the worker stops asking until it restarts.
- **If a job fails**, the website shows the reason in plain words (for example "the tool has no
  reference tree for Pluteus yet"). Nothing is retried by itself: submit it again after fixing.
- **If the Mac restarts in the middle of a job**, the worker marks that job as failed when it starts
  again, so it doesn't look like it is running forever.
- **If the website or internet is down**, the worker waits longer between tries (up to 10 minutes)
  and carries on when it's back.
- **After a power cut** the worker starts once you log in. To have it resume without you, turn on
  automatic login (System Settings → Users & Groups); macOS doesn't allow that while FileVault is on.

## For the curious: what the worker says to the website

| Request | Answer |
| --- | --- |
| `POST /api/explorer/worker/jobs/claim` | nothing waiting, or the job (sequences, genus, options) and the genus's paper files |
| `GET /api/explorer/worker/sources/<id>/file` | a paper file, checked against its SHA-256 |
| `POST /api/explorer/worker/jobs/<id>/running` | progress notes, shown on the job page |
| `POST /api/explorer/worker/jobs/<id>/result` | the verdicts (`mv-placement-result/1`); the website refuses any verdict without evidence, provenance and credits |
| `POST /api/explorer/worker/jobs/<id>/failed` | the reason a job could not be finished |
| `POST /api/explorer/worker/rebuilds/claim` | nothing waiting, or a rebuild (`mv-rebuild-job/1`: the tree, the tips left out, the outgroup) |
| `GET /api/explorer/worker/trees/<id>/file` | the tree file the rebuild names, checked against its SHA-256 |
| `POST /api/explorer/worker/rebuilds/<id>/running`, `/result`, `/failed` | as for jobs; the result (`mv-rebuild-result/1`) is refused without model, support, the alignment analysed, methods and credits |

The website's side is described in mycoview-website `explorer/PLACEMENT.md`. Each result explains
its numbers for learners: [reading-a-result.md](reading-a-result.md). Paper files are downloaded and
checked, but this version does not use them in verdicts yet; results say so.

Tested end to end against the real website code running locally (`tests/e2e_website/run_e2e.mjs`),
with a stand-in for Cloudflare Access. Not yet tested on the Mac Studio itself.
