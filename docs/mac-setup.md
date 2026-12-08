# Running the tool on your Mac Studio

Decided 2026-12-06: for the next months the tool runs on Donn's Mac Studio, for Donn and a
few others. It goes on a rented server only once it is ready for the public website (at
least six months away). Moving takes about a day: same programs, same files.

## One-time setup (about 20 minutes, mostly waiting)

1. **Keep the Mac awake.** System Settings → Energy: turn on "Prevent automatic sleeping
   when the display is off" and "Start up automatically after a power failure". Keep the
   Ethernet cable in.
2. **Open Terminal** (Applications → Utilities → Terminal) and paste this one line:

   ```
   curl -fsSL https://raw.githubusercontent.com/donnbialik/mycoview-placement/main/scripts/setup_mac.sh | bash
   ```

3. **If a window asks to install "command line developer tools"**, click Install, wait for
   it to finish, then paste the same line again. This is Apple's free C compiler; two of the
   programs (mPTP and ASAP) have to be built from their source code on a Mac.
4. **Wait.** The script puts everything in one folder, `~/mycoview`. It installs nothing
   system-wide and never asks for your password. It downloads the programs at the exact
   versions used for the Clitocybula pilot and builds mPTP and ASAP.
5. **Check the end of the output.** Every program should say `ok`, and the tests should
   say `passed`. If anything says `MISSING` or `failed`, copy the last 30 lines and send
   them over.

To check again later: `bash ~/mycoview/mycoview-placement/scripts/setup_mac.sh --check`.
To update to the newest code: paste the line from step 2 again.

## What you can run today

- `mycoview-placement identity query.fasta references.fasta`: adjusted identity of one
  sequence to a set of references, best first. Run it from the `~/mycoview` folder with
  `~/mycoview/mamba/envs/mycoview/bin` on your PATH.
- The Clitocybula pilot and benchmark scripts (see the READMEs in `reference-data/clitocybula/`).

- `mycoview-placement run my.fasta --genus Clitocybula --out results/run1`: the full verdict
  for your own sequences (genus check, placement, mPTP, ASAP, identity), with its evidence, in
  `results/run1/result.json`. Try it with `tests/data/worker_demo.fasta`.

## Letting a few other people use it

Others submit sequences on mycoview.com/explorer/placement/ (behind the Explorer sign-in), and
the Mac collects the jobs: see [worker.md](worker.md). The Mac only calls out to the website, so
no tunnel and no router ports are needed.

## What happens if the Mac or the internet goes down

Jobs wait on the website until it's back; the worker picks them up then. Nothing is lost.
