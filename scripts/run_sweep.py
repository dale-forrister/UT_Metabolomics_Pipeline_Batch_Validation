#!/usr/bin/env python3
"""
Run every batch of one sweep through mzmine on the command line, then score the
outputs with score_mzmine_sweeps.R.

    python3 scripts/run_sweep.py sweeps/r1_ms1_noise              # run all, then score
    python3 scripts/run_sweep.py sweeps/r1_ms1_noise --dry-run    # show what would run
    python3 scripts/run_sweep.py sweeps/r1_ms1_noise --only r1_ms1_noise_ms1nf5
    python3 scripts/run_sweep.py sweeps/r1_ms1_noise --score-only # just (re)score finished runs

Reads sweeps/<name>/manifest.csv (written by make_sweep() in make_mzmine_sweep.R).
Runs are sequential. A run is marked finished by <output_dir>/<label>.done, written
only after mzmine exits 0 and the annotation export exists; finished runs are skipped
unless --force. mzmine output goes to sweeps/<name>/logs/<label>.log.
"""
import argparse, csv, datetime, glob, os, shlex, subprocess, sys, time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# mzmine executable: $MZMINE if set, else the BRCF pod install. Override with --mzmine.
MZMINE = os.environ.get("MZMINE") or "/stor/work/Sedio/software/mzmine_41090/bin/mzmine"
# Default JVM heap for mzmine: $MZMINE_XMX if set (e.g. "48G"), else unset. Override with --xmx.
MZMINE_XMX = os.environ.get("MZMINE_XMX") or ""


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("sweep_dir", help="e.g. sweeps/r1_ms1_noise")
    ap.add_argument("--mzmine", default=MZMINE, help="mzmine executable (default: %(default)s)")
    ap.add_argument("--user", default="auto",
                    help="mzmine user file (.mzuser) for headless login; 'auto' = the one file in "
                         "~/.mzmine/users/ (created by logging in once in the mzmine GUI); 'none' = do not pass")
    ap.add_argument("--mzmine-args", default="--batch {batch}",
                    help='arguments for mzmine; {batch} is replaced by the batch path (default: "%(default)s"). '
                         'Extra options, e.g. "--batch {batch} --memory all" (see mzmine --help)')
    ap.add_argument("--xmx", default=MZMINE_XMX,
                    help="JVM max heap for mzmine, passed via _JAVA_OPTIONS=-Xmx<val> (e.g. 48G). "
                         "Default: $MZMINE_XMX if set, else mzmine's own default.")
    ap.add_argument("--only", default="", help="comma-separated run labels")
    ap.add_argument("--force", action="store_true", help="re-run runs that are already finished")
    ap.add_argument("--dry-run", action="store_true", help="print commands, run nothing")
    ap.add_argument("--no-score", action="store_true", help="skip scoring after the runs")
    ap.add_argument("--score-only", action="store_true", help="do not run mzmine, only score")
    a = ap.parse_args()

    sweep_dir = os.path.abspath(os.path.join(ROOT, a.sweep_dir) if not os.path.isabs(a.sweep_dir) else a.sweep_dir)
    rows = list(csv.DictReader(open(os.path.join(sweep_dir, "manifest.csv"), newline="")))
    if a.only:
        keep = set(a.only.split(","))
        rows = [r for r in rows if r["label"] in keep]
    log_dir = os.path.join(sweep_dir, "logs")
    user_args = []
    if a.user == "auto":
        users = sorted(glob.glob(os.path.expanduser("~/.mzmine/users/*.mzuser")))
        if len(users) == 1:
            user_args = ["-user", users[0]]
        elif not a.score_only:
            sys.exit(f"Found {len(users)} mzmine user files in ~/.mzmine/users/; log in once in the mzmine GUI, "
                     "or choose one with --user <file>")
    elif a.user != "none":
        user_args = ["-user", os.path.expanduser(a.user)]
    os.makedirs(log_dir, exist_ok=True)

    # Build the environment mzmine runs in; inject -Xmx into _JAVA_OPTIONS if requested.
    run_env = os.environ.copy()
    if a.xmx:
        jopts = run_env.get("_JAVA_OPTIONS", "").strip()
        run_env["_JAVA_OPTIONS"] = (jopts + " " if jopts else "") + f"-Xmx{a.xmx}"
    print(f"mzmine: {a.mzmine}" + (f"   _JAVA_OPTIONS={run_env['_JAVA_OPTIONS']}" if a.xmx else ""))

    status = []
    if not a.score_only:
        for i, r in enumerate(rows, 1):
            label, out_dir = r["label"], r["output_dir"]
            batch = os.path.join(sweep_dir, r["batch_file"])
            done = os.path.join(out_dir, f"{label}.done")
            cmd = [a.mzmine] + [os.path.expanduser(x) for x in shlex.split(a.mzmine_args.format(batch=shlex.quote(batch)))] + user_args
            head = f"[{i}/{len(rows)}] {label}"
            if os.path.exists(done) and not a.force:
                print(f"{head}: already finished, skipping"); status.append((label, "skipped")); continue
            if a.dry_run:
                print(f"{head}:\n   {' '.join(shlex.quote(c) for c in cmd)}\n   -> {out_dir}"); continue
            os.makedirs(out_dir, exist_ok=True)
            if os.path.exists(done):
                os.remove(done)
            log = os.path.join(log_dir, f"{label}.log")
            print(f"{head}: running mzmine (log: {os.path.relpath(log, ROOT)})", flush=True)
            t0 = time.time()
            with open(log, "w") as fh:
                rc = subprocess.call(cmd, stdout=fh, stderr=subprocess.STDOUT, cwd=ROOT, env=run_env)
            mins = (time.time() - t0) / 60
            ok = rc == 0 and os.path.exists(os.path.join(out_dir, f"{label}_annotations.csv"))
            if ok:
                with open(done, "w") as fh:
                    fh.write(f"finished {datetime.datetime.now().isoformat(timespec='seconds')} in {mins:.1f} min\n")
            print(f"{head}: {'done' if ok else f'FAILED (exit {rc})'} in {mins:.1f} min", flush=True)
            status.append((label, "done" if ok else "FAILED"))

    if a.dry_run:
        return
    if status:
        print("\nSummary:")
        for label, s in status:
            print(f"   {s:8s} {label}")
    if not a.no_score:
        cmd = ["Rscript", os.path.join(ROOT, "scripts", "score_mzmine_sweeps.R"),
               f"--sweep_dir={os.path.relpath(sweep_dir, ROOT)}"]
        if a.only:
            cmd.append(f"--only={a.only}")
        print("\nScoring:", " ".join(cmd), flush=True)
        rc = subprocess.call(cmd, cwd=ROOT)
        # EIC plot per finished run: raw EICs, truth list, mzmine feature rows, this run's scores
        with open(os.path.join(sweep_dir, "manifest.csv")) as fh:
            runs = list(csv.DictReader(fh))
        for r in runs:
            if a.only and r["label"] not in a.only.split(","):
                continue
            if not os.path.exists(os.path.join(r["output_dir"], r["label"] + "_full_feature_table.csv")):
                continue
            print(f"EIC plot: {r['label']}", flush=True)
            subprocess.call(["Rscript", os.path.join(ROOT, "scripts", "plot_eic_features.R"),
                             f"--run_dir={r['output_dir']}",
                             f"--out_dir={os.path.relpath(os.path.join(sweep_dir, 'results'), ROOT)}"],
                            cwd=ROOT, stdout=subprocess.DEVNULL)
        sys.exit(rc)


if __name__ == "__main__":
    main()
