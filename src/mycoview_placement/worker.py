"""Collect placement jobs from mycoview.com, run them on this computer, and send the results back.

    mycoview-placement worker            # keep asking for work about once a minute (what launchd runs)
    mycoview-placement worker --once     # ask once, run the job if there is one, then stop
    mycoview-placement worker --check    # only test the connection and the sign-in, take no job

How it talks to the website (protocol: mycoview-website, explorer/PLACEMENT.md):
  POST /api/explorer/worker/jobs/claim           -> 204 nothing waiting, or {id, sha256, job, sources}
  GET  /api/explorer/worker/sources/<id>/file    -> a paper file's bytes (header x-sha256)
  POST /api/explorer/worker/jobs/<id>/running    -> a progress note
  POST /api/explorer/worker/jobs/<id>/result     -> the mv-placement-result/1 object
  POST /api/explorer/worker/jobs/<id>/failed     -> a plain-words reason
Rebuilds of a person's version of a reviewer tree (rebuild.py) have their own queue, asked when no job waits:
  POST /api/explorer/worker/rebuilds/claim       -> 204 nothing waiting, or {id, sha256, job} (mv-rebuild-job/1);
                                                    404 on a website without rebuilds (then not asked again)
  GET  /api/explorer/worker/trees/<id>/file      -> the tree file the rebuild names (it carries the alignment)
  POST /api/explorer/worker/rebuilds/<id>/running | result | failed
Every request carries the Cloudflare Access service token (CF-Access-Client-Id and
CF-Access-Client-Secret). The computer only calls out; nothing on the internet can reach in.

Settings come from environment variables, or from ~/mycoview/worker.env (KEY=value lines; keep it
readable only by you: chmod 600). See docs/worker.md.
  CF_ACCESS_CLIENT_ID, CF_ACCESS_CLIENT_SECRET   the service token (required)
  MYCOVIEW_URL         default https://mycoview.com
  MYCOVIEW_BIN         folder of the programs (default ~/mycoview/mamba/envs/mycoview/bin if it exists)
  MYCOVIEW_ASAP        ASAP binary (default: asap in MYCOVIEW_BIN)
  MYCOVIEW_THREADS     default 4
  MYCOVIEW_JOBS        folder for each job's files (default ~/mycoview/jobs)
  MYCOVIEW_POLL_SECONDS  default 60
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import socket
import stat
import sys
import time
import traceback
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

from . import __version__
from .run import JobError, run_job
from .rebuild import run_rebuild

HOME = Path(os.environ.get("MYCOVIEW_HOME", Path.home() / "mycoview"))
CONFIG = HOME / "worker.env"
KEEP_JOB_FOLDERS = 100


def log(msg: str) -> None:
    print(f"{datetime.now().astimezone().strftime('%Y-%m-%d %H:%M:%S')}  {msg}", flush=True)


# ----------------------------------------------------------------------------- settings

def load_settings(path: Path = CONFIG) -> dict:
    s = {}
    if path.exists():
        mode = path.stat().st_mode
        if mode & (stat.S_IRWXG | stat.S_IRWXO):
            log(f"warning: {path} can be read by other users of this Mac; run: chmod 600 {path}")
        for line in path.read_text().splitlines():
            line = line.strip()
            if line and not line.startswith("#") and "=" in line:
                k, v = line.split("=", 1)
                s[k.strip()] = v.strip().strip('"').strip("'")
    for k in ("CF_ACCESS_CLIENT_ID", "CF_ACCESS_CLIENT_SECRET", "MYCOVIEW_URL", "MYCOVIEW_BIN", "MYCOVIEW_ASAP",
              "MYCOVIEW_THREADS", "MYCOVIEW_JOBS", "MYCOVIEW_POLL_SECONDS"):
        if os.environ.get(k):
            s[k] = os.environ[k]
    default_bin = HOME / "mamba" / "envs" / "mycoview" / "bin"
    s.setdefault("MYCOVIEW_URL", "https://mycoview.com")
    s["MYCOVIEW_URL"] = s["MYCOVIEW_URL"].rstrip("/")
    if not s.get("MYCOVIEW_BIN") and default_bin.is_dir():
        s["MYCOVIEW_BIN"] = str(default_bin)
    s.setdefault("MYCOVIEW_THREADS", "4")
    s.setdefault("MYCOVIEW_JOBS", str(HOME / "jobs"))
    s.setdefault("MYCOVIEW_POLL_SECONDS", "60")
    if s.get("MYCOVIEW_FETCH_CACHE"):          # saved downloads (ondemand.cache_dir); "off" switches them off
        os.environ.setdefault("MYCOVIEW_FETCH_CACHE", s["MYCOVIEW_FETCH_CACHE"])
    return s


# ----------------------------------------------------------------------------- talking to the website

class Http:
    def __init__(self, s: dict):
        if not s.get("CF_ACCESS_CLIENT_ID") or not s.get("CF_ACCESS_CLIENT_SECRET"):
            raise SystemExit(f"The service token is missing: put CF_ACCESS_CLIENT_ID and CF_ACCESS_CLIENT_SECRET in "
                             f"{CONFIG} (see docs/worker.md).")
        self.base = s["MYCOVIEW_URL"] + "/api/explorer/worker"
        self.headers = {"CF-Access-Client-Id": s["CF_ACCESS_CLIENT_ID"],
                        "CF-Access-Client-Secret": s["CF_ACCESS_CLIENT_SECRET"],
                        "User-Agent": f"mycoview-placement-worker/{__version__}"}

    def call(self, method: str, path: str, body=None, timeout=60):
        """(status, headers, bytes). Redirects are not followed: Access answers a refused token with one."""
        data = None if body is None else json.dumps(body).encode()
        h = dict(self.headers)
        if body is not None:
            h["content-type"] = "application/json"
        req = urllib.request.Request(self.base + path, data=data, method=method, headers=h)
        opener = urllib.request.build_opener(_NoRedirect)
        try:
            with opener.open(req, timeout=timeout) as r:
                return r.status, dict(r.headers), r.read()
        except urllib.error.HTTPError as e:
            return e.code, dict(e.headers or {}), e.read() if e.fp else b""

    def post(self, path, body):
        st, _h, b = self.call("POST", path, body)
        return st, _json(b)


class _NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, *a, **k):
        return None


def _json(b: bytes):
    try:
        return json.loads(b.decode() or "null")
    except (ValueError, UnicodeDecodeError):
        return None


def explain(status: int, body) -> str:
    """A plain-words reading of an answer that is not what we hoped for."""
    msg = (body or {}).get("error") if isinstance(body, dict) else None
    if status in (301, 302, 303, 307, 308) or (status in (401, 403) and not msg):
        return ("Cloudflare Access did not let the service token through. Check step 5 of docs/worker.md "
                "(a Service Auth policy for the token on the worker path) and that the Client ID and Secret "
                "in worker.env are copied exactly.")
    if status == 503 and msg and "WORKER_CLIENT_ID" in msg:
        return "The website does not know this computer yet: set WORKER_CLIENT_ID (step 6 of docs/worker.md)."
    if status == 403 and msg:
        return (f"The website refused this token ({msg}). WORKER_CLIENT_ID on the website must equal the "
                f"Client ID in worker.env (step 6).")
    if status == 503 and msg:
        return f"The website is not ready: {msg}."
    detail = (body or {}).get("detail") if isinstance(body, dict) else None
    return f"HTTP {status}: {msg or 'no message'}" + (f" ({detail})" if detail else "")


# ----------------------------------------------------------------------------- paper files

def fetch_sources(http: Http, sources: list[dict], cache: Path) -> list[dict]:
    """Download the genus's paper files once each, check their SHA-256, and list them for the result.
    This engine version does not use them yet (spec: importing published trees is planned), so the
    result says so instead of implying they were part of the verdict."""
    cache.mkdir(parents=True, exist_ok=True)
    out = []
    for s in sources or []:
        entry = dict(id=s.get("id"), kind=s.get("kind"), filename=s.get("filename"), sha256=s.get("sha256"),
                     citation=s.get("citation"), doi=s.get("doi"), used=False,
                     note="received and checked; this engine version does not use paper files in the verdict yet")
        f = cache / str(s.get("sha256"))
        try:
            if not f.exists():
                st, h, b = http.call("GET", f"/sources/{s['id']}/file", timeout=300)
                if st != 200:
                    raise RuntimeError(explain(st, _json(b)))
                digest = hashlib.sha256(b).hexdigest()
                if digest != s.get("sha256") or (h.get("x-sha256") or h.get("X-Sha256") or digest) != digest:
                    raise RuntimeError("the downloaded file's SHA-256 does not match the library's")
                tmp = f.with_suffix(".part")
                tmp.write_bytes(b)
                tmp.replace(f)
        except Exception as e:     # a paper file that can't be fetched must not stop the verdict
            entry["note"] = f"could not be downloaded: {e}"
        out.append(entry)
    return out


# ----------------------------------------------------------------------------- one job

def handle(http: Http, s: dict, claim: dict) -> str:
    jid, job = claim["id"], claim["job"]
    jobs = Path(s["MYCOVIEW_JOBS"])
    folder = jobs / f"job-{jid}"
    if folder.exists():
        shutil.rmtree(folder)
    folder.mkdir(parents=True)
    (jobs / "current.json").write_text(json.dumps(dict(id=jid, started=time.time())))
    (folder / "claim.json").write_text(json.dumps(claim, indent=1) + "\n")
    host = socket.gethostname().split(".")[0]
    log(f"job {jid}: {len(job.get('queries', []))} sequence(s), genus {job.get('genus')}")

    def note(text):
        st, b = http.post(f"/jobs/{jid}/running", {"note": text[:2000]})
        if st != 200:
            log(f"job {jid}: progress note not stored ({explain(st, b)})")

    try:
        note(f"started on {host} (mycoview-placement {__version__})")
        papers = fetch_sources(http, claim.get("sources") or [], jobs / "paper-files")
        result = run_job(job, folder, threads=int(s["MYCOVIEW_THREADS"]), bin_dir=s.get("MYCOVIEW_BIN", ""),
                         asap=s.get("MYCOVIEW_ASAP", ""), paper_files=papers, progress=note)
    except JobError as e:
        return fail(http, jid, str(e), jobs)
    except Exception as e:
        (folder / "error.txt").write_text(traceback.format_exc())
        return fail(http, jid, f"the analysis computer hit an unexpected error ({type(e).__name__}: {e}); "
                               f"details are in {folder / 'error.txt'} on the Mac", jobs)
    log_wanted(result, jid)
    st, b = http.post(f"/jobs/{jid}/result", result)
    (jobs / "current.json").unlink(missing_ok=True)
    if st == 201:
        log(f"job {jid}: result stored ({', '.join(q['verdict'] for q in result['queries'])})")
        return "done"
    if st == 400:
        problems = (b or {}).get("detail") or []
        (folder / "refused.json").write_text(json.dumps(b, indent=1) + "\n")
        return fail(http, jid, "the website refused the result: " + "; ".join(map(str, problems))[:3500], jobs)
    log(f"job {jid}: result not stored: {explain(st, b)}")
    return "not stored"


WANTED = HOME / "wanted_genera.tsv"


def log_wanted(result: dict, jid, path: Path | None = None) -> None:
    """Append the genera people submitted sequences of but the tool has no tree for (date, job, genus,
    how many sequences). This list says which genus to build next."""
    path = path or WANTED
    counts: dict[str, int] = {}
    for q in result.get("queries", []):
        if q.get("wanted_genus"):
            counts[q["wanted_genus"]] = counts.get(q["wanted_genus"], 0) + 1
    if not counts:
        return
    new = not path.exists()
    with open(path, "a") as fh:
        if new:
            fh.write("date\tjob\tgenus\tsequences\n")
        day = datetime.now(timezone.utc).strftime("%Y-%m-%d")
        for g, n in sorted(counts.items()):
            fh.write(f"{day}\t{jid}\t{g}\t{n}\n")


def fail(http: Http, jid, reason: str, jobs: Path) -> str:
    log(f"job {jid}: failed: {reason}")
    st, b = http.post(f"/jobs/{jid}/failed", {"reason": reason[:4000]})
    if st != 200:
        log(f"job {jid}: could not report the failure ({explain(st, b)})")
    (jobs / "current.json").unlink(missing_ok=True)
    return "failed"


def recover(http: Http, jobs: Path) -> None:
    """If the worker stopped in the middle of a job (power cut, restart), tell the website, so the job
    doesn't look like it is running forever. The person can submit it again."""
    cur = jobs / "current.json"
    if cur.exists():
        try:
            c = json.loads(cur.read_text())
            if c.get("kind") == "rebuild":
                http.post(f"/rebuilds/{c['id']}/failed", {"reason": "the analysis computer restarted while this rebuild was running; please ask for it again"})
                cur.unlink(missing_ok=True)
            else:
                fail(http, c["id"], "the analysis computer restarted while this job was running; please submit it again", jobs)
        except (ValueError, KeyError):
            cur.unlink(missing_ok=True)


def tidy(jobs: Path) -> None:
    folders = sorted((p for p in [*jobs.glob("job-*"), *jobs.glob("rebuild-*")] if p.is_dir()), key=lambda p: p.stat().st_mtime)
    for p in folders[:-KEEP_JOB_FOLDERS]:
        shutil.rmtree(p, ignore_errors=True)


# ----------------------------------------------------------------------------- rebuilds

def handle_rebuild(http: Http, s: dict, claim: dict) -> str:
    rid, job = claim["id"], claim["job"]
    jobs = Path(s["MYCOVIEW_JOBS"])
    folder = jobs / f"rebuild-{rid}"
    if folder.exists():
        shutil.rmtree(folder)
    folder.mkdir(parents=True)
    (jobs / "current.json").write_text(json.dumps(dict(id=rid, kind="rebuild", started=time.time())))
    (folder / "claim.json").write_text(json.dumps(claim, indent=1) + "\n")
    host = socket.gethostname().split(".")[0]
    t = job.get("tree") or {}
    log(f"rebuild {rid}: version {job.get('version', {}).get('name')!r} of {t.get('id')}, {len(job.get('drop') or [])} tips left out")

    def note(text):
        st, b = http.post(f"/rebuilds/{rid}/running", {"note": text[:2000]})
        if st != 200:
            log(f"rebuild {rid}: progress note not stored ({explain(st, b)})")

    def failed(reason: str) -> str:
        log(f"rebuild {rid}: failed: {reason}")
        st, b = http.post(f"/rebuilds/{rid}/failed", {"reason": reason[:4000]})
        if st != 200:
            log(f"rebuild {rid}: could not report the failure ({explain(st, b)})")
        (jobs / "current.json").unlink(missing_ok=True)
        return "failed"

    try:
        note(f"started on {host} (mycoview-placement {__version__})")
        st, h, raw = http.call("GET", f"/trees/{t.get('id')}/file", timeout=300)
        if st != 200:
            return failed(f"the tree file could not be downloaded: {explain(st, _json(raw))}")
        if hashlib.sha256(raw).hexdigest() != t.get("sha256"):
            return failed("the tree file that arrived is not the one the rebuild names (its fingerprint differs)")
        (folder / "tree.json").write_bytes(raw)
        result = run_rebuild(job, json.loads(raw), folder, threads=int(s["MYCOVIEW_THREADS"]),
                             bin_dir=s.get("MYCOVIEW_BIN", ""), progress=note)
    except JobError as e:
        return failed(str(e))
    except Exception as e:
        (folder / "error.txt").write_text(traceback.format_exc())
        return failed(f"the analysis computer hit an unexpected error ({type(e).__name__}: {e}); "
                      f"details are in {folder / 'error.txt'} on the Mac")
    st, b = http.post(f"/rebuilds/{rid}/result", result)
    (jobs / "current.json").unlink(missing_ok=True)
    if st == 201:
        log(f"rebuild {rid}: result stored ({result['tips']} tips, {result['model']}, {result['seconds']} s)")
        return "done"
    if st == 400:
        (folder / "refused.json").write_text(json.dumps(b, indent=1) + "\n")
        return failed("the website refused the result: " + "; ".join(map(str, (b or {}).get("detail") or []))[:3500])
    log(f"rebuild {rid}: result not stored: {explain(st, b)}")
    return "not stored"


def claim_rebuild(http: Http, s: dict) -> str:
    """Ask for a rebuild. A website without rebuilds answers 404 (or 503 before its database update): then
    stay quiet and ask again only after the worker restarts (the nightly update restarts it)."""
    if not getattr(http, "rebuilds_offered", True):
        return "idle"
    st, _h, b = http.call("POST", "/rebuilds/claim", {"engine": f"mycoview-placement {__version__}"})
    if st == 204 or st == 409:
        return "idle"
    body = _json(b)
    if st in (404, 503):
        http.rebuilds_offered = False
        log(f"rebuilds: not offered by the website ({explain(st, body)}); asking again after the next restart")
        return "idle"
    if st == 200 and isinstance(body, dict) and "job" in body:
        return handle_rebuild(http, s, body)
    raise RuntimeError(explain(st, body))


# ----------------------------------------------------------------------------- loop

def claim_once(http: Http, s: dict) -> str:
    st, h, b = http.call("POST", "/jobs/claim", {"engine": f"mycoview-placement {__version__}"})
    if st == 204:
        return claim_rebuild(http, s)
    body = _json(b)
    if st == 200 and isinstance(body, dict) and "job" in body:
        return handle(http, s, body)
    if st == 409:
        return "idle"          # another worker took it; ask again next time
    raise RuntimeError(explain(st, body))


def check(http: Http, s: dict) -> int:
    """Signs in and asks for an address that does not exist: a 'no such endpoint' answer from the website
    proves the token got through Access and the website accepted it, without taking a job."""
    print(f"website: {s['MYCOVIEW_URL']}")
    try:
        st, _h, b = http.call("GET", "/ping", timeout=30)
    except OSError as e:
        print(f"could not reach the website: {e}")
        return 1
    body = _json(b)
    if st == 404 and isinstance(body, dict) and body.get("error") == "no such endpoint":
        print("ok: the service token gets through Cloudflare Access and the website accepts it")
        ok = True
    else:
        print("not yet: " + explain(st, body))
        ok = False
    try:
        from .run import find_tools
        b_, a_ = find_tools(s.get("MYCOVIEW_BIN", ""), s.get("MYCOVIEW_ASAP", ""))
        print(f"ok: programs found ({b_ or 'PATH'}), ASAP at {a_}")
    except JobError as e:
        print(f"not yet: {e}")
        ok = False
    return 0 if ok else 1


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="mycoview-placement worker", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--once", action="store_true", help="ask once, run the job if there is one, then stop")
    ap.add_argument("--check", action="store_true", help="test the connection and sign-in only")
    ap.add_argument("--config", default=str(CONFIG), help=f"settings file (default {CONFIG})")
    a = ap.parse_args(argv)
    s = load_settings(Path(a.config))
    http = Http(s)
    if a.check:
        return check(http, s)
    jobs = Path(s["MYCOVIEW_JOBS"])
    jobs.mkdir(parents=True, exist_ok=True)
    recover(http, jobs)
    poll = max(15, int(s["MYCOVIEW_POLL_SECONDS"]))
    log(f"worker {__version__} asking {s['MYCOVIEW_URL']} for jobs" + ("" if a.once else f" every {poll} s"))
    wait, last_problem = poll, ""
    while True:
        try:
            outcome = claim_once(http, s)
            wait, last_problem = poll, ""
            if outcome not in ("idle",):
                tidy(jobs)
                if not a.once:
                    continue       # there may be more waiting: ask again straight away
        except (OSError, RuntimeError) as e:
            problem = str(e)
            if problem != last_problem:
                log(f"problem: {problem}")
            last_problem = problem
            wait = min(wait * 2, 600)   # back off up to 10 minutes while the website or network is down
            if a.once:
                return 1
        if a.once:
            return 0
        time.sleep(wait)


if __name__ == "__main__":
    sys.exit(main())
