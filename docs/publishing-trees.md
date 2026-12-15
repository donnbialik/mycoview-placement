# Publishing reviewer trees by itself

After a one-time setup, a tree reaches the website with no steps from anyone: when anything that changes a tree is
merged into `main`, GitHub exports every tree listed in `reference-data/published_trees.tsv` and uploads the ones whose
content changed (workflow `.github/workflows/publish-trees.yml`, script `scripts/publish_trees.py`).

What reviewers see:

- **One permanent link per tree:** `mycoview.com/explorer/tree/?id=pluteus` (the tree's *series*). It always opens the
  newest revision. Older revisions stay on the website and can still be opened by their own id.
- **Their answers carry forward.** An answer given on an older revision counts on the newer one for the same tip
  (same GenBank accession). If the tip now sits somewhere else in the tree, the viewer marks the answer *moved*, so
  the reviewer can look again. Nothing is copied or rewritten: each answer stays recorded against the revision (and
  tree file fingerprint) it was given on.
- **The alignment comes inside the tree file**, so there is nothing to add afterwards.

A revision's id is `<series>-<build date>-<8 characters of its content fingerprint>`, e.g. `pluteus-2026-12-08-1e70ec4f`.
The fingerprint leaves out the export time and the exporter's version, so exporting unchanged data never makes a new
revision.

## One-time setup (about 10 minutes)

This is the same kind of login the Mac worker uses (docs/worker.md), but a separate one: it can only add tree revisions
and see which revision is newest. It cannot read answers, withdraw trees or touch jobs.

1. **Make the login.** dash.cloudflare.com → **Zero Trust** → **Access controls → Service credentials → Service
   Tokens** → **Create Service Token**. Name: `mycoview-github-publisher`. Duration: 1 year (calendar reminder a week
   before). **Generate token**, and keep the page open: it shows the Client ID and the Client Secret once.
2. **Let it through.** Zero Trust → **Access controls → Policies**: open the reusable policy `Mac Studio worker`
   (action Service Auth) and add a second Include: selector **Service Token**, value `mycoview-github-publisher`.
   Save. (Or make a new Service Auth policy with that token and add it to the Explorer application.)
3. **Tell the website.** Main dashboard → **Workers & Pages** → `mycogeeky-website` → **Settings → Variables and
   Secrets** → **Add**: Type Text, Name `PUBLISHER_CLIENT_ID`, Value = the Client ID (not the secret), Production.
   Then **Deployments** → latest production deployment → **Retry deployment**.
4. **Give GitHub the login.** github.com/donnbialik/mycoview-placement → **Settings → Secrets and variables →
   Actions** → **New repository secret**, twice: `MYCOVIEW_PUBLISH_CLIENT_ID` = Client ID, and
   `MYCOVIEW_PUBLISH_CLIENT_SECRET` = Client Secret.
5. **Run it once.** Repository → **Actions** → *Publish reviewer trees* → **Run workflow**. The run's summary lists
   each tree as `PUBLISHED`, `unchanged`, or `NOT published` with the reason.

Until step 4 is done, every run is a dry run: it exports and checks the trees and uploads nothing.

## Day to day

- **Change a tree:** merge the change into `main`. Within a few minutes the new revision is live at the same link.
- **Add a tree:** add a row to `reference-data/published_trees.tsv` (`series` is its permanent name; `data`, `folder`
  and `tree_dir` say where its files are; `current_names` = `yes` shows curated names; `title` is optional).
- **Stop publishing a tree:** delete its row. What was published stays on the website; withdraw it on the set-up page
  if reviewers should no longer see it.
- **By hand:** `python scripts/publish_trees.py --dry-run` shows what would be published; with the two
  `MYCOVIEW_PUBLISH_*` variables set it publishes.
- The set-up page's manual upload still works, for trees that are not in the list.

## If a run says NOT published

| Message | What to fix |
| --- | --- |
| HTTP 403 from Cloudflare / "sign-in" | Step 2 (policy must be Service Auth and include the publisher token) or the GitHub secrets don't match the token |
| "the website does not know the publisher yet" | Step 3, including Retry deployment |
| "only the publisher can use these endpoints" | `PUBLISHER_CLIENT_ID` is not this token's Client ID |
| "the database needs the tree-review update" | Apply the database updates on the set-up page |
| export failed | A tree's files in `reference-data/` are incomplete; the message names the file |
