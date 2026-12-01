#!/usr/bin/env python3
"""
Repoint absolute paths inside the repository's batch files and sweep manifests
after the project folder has been copied or moved (e.g. Mac -> compute pod).

It does a plain substring replacement of each OLD prefix with its NEW prefix in
every matched text file, in place, and prints a count per file. Replacements are
applied longest-OLD-first so a shorter prefix never clobbers a longer one that
contains it (e.g. ".../param_sweep_2026" vs ".../param_sweep_2026_libV3").

Only `*.mzbatch` files and `manifest.csv` files are touched; `mzmine_out/`,
`.git/` and any `logs/` directory are never entered (mzmine_out/ is a backup of
the original runs and keeps its original paths; README/docs prose is left alone).

Usage
-----
    # dry run with the built-in pod maps (shows counts, writes nothing)
    python3 scripts/repoint_paths.py --dry-run
    # apply the built-in pod maps
    python3 scripts/repoint_paths.py
    # custom maps (repeat --old/--new in matching pairs); these REPLACE the defaults
    python3 scripts/repoint_paths.py --old /OLD/PREFIX --new /NEW/PREFIX [--old ... --new ...]

The built-in maps below encode the move from Dale's Mac to the BRCF pod. After a
future copy or move, either edit DEFAULTS or pass --old/--new pairs. The script is
idempotent: a second run finds nothing to change.
"""
import argparse
import os
import re
import sys

# Repo root = parent of this script's directory.
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# Built-in Mac -> pod maps (OLD, NEW). Order here is irrelevant: the script sorts
# by descending len(OLD) before applying.
_MAC_PROJECT_LIBV3 = ("/Users/dlforrister/Documents/Work/Research_Projects_Publications/"
                      "Teaching_Material/Chemical_Ecology_2026/LCMS_Analysis_mzmine_param_sweep_2026_libV3")
_MAC_PROJECT_OLD = ("/Users/dlforrister/Documents/Work/Research_Projects_Publications/"
                    "Teaching_Material/Chemical_Ecology_2026/LCMS_Analysis_mzmine_param_sweep_2026")
_MAC_MS2DEEPSCORE = "/Users/dlforrister/.mzmine/external_resources/models/dreams/ms2deepscore_model_java.pt"
_MAC_DREAMS = "/Users/dlforrister/.mzmine/external_resources/models/dreams/DreaMS_embedding_model_torchscript.pt"

# Pod targets.
_POD_MS2DEEPSCORE = "/stor/work/Sedio/software/mzmine/external_resources/models/ms2deepscore/ms2deepscore_model_java.pt"
# The DreaMS .pt on the pod is a directory holding the real file one level deeper.
_POD_DREAMS = ("/stor/work/Sedio/software/mzmine/external_resources/models/dreams/"
               "DreaMS_embedding_model_torchscript.pt/dreams/DreaMS_embedding_model_torchscript.pt")

DEFAULTS = [
    (_MAC_PROJECT_LIBV3, ROOT),
    (_MAC_PROJECT_OLD, ROOT),
    # Model files: the Mac kept both models under one `dreams/` folder; the pod has
    # ms2deepscore in its own folder and the DreaMS .pt nested one level deeper, so
    # these are mapped as explicit file paths, not as a `dreams/` folder prefix.
    (_MAC_MS2DEEPSCORE, _POD_MS2DEEPSCORE),
    (_MAC_DREAMS, _POD_DREAMS),
]

# Files to rewrite and directories never to enter.
INCLUDE_NAMES = {"manifest.csv"}
INCLUDE_EXTS = {".mzbatch"}
SKIP_DIRS = {"mzmine_out", ".git", "logs"}


# A mzmine FileNameParameter stores an absolute path as the element text and an
# optional relative_path attribute (relative to the .mzbatch file's own directory).
# After a move the absolute text is repointed above, but the relative_path attribute
# is left pointing at the old tree. This recomputes it from the (now-correct) absolute
# path, exactly as make_mzmine_sweep.R's .fix_relative_paths does, so every batch is
# internally consistent and runnable whether mzmine resolves by absolute or relative.
_RELPATH_RE = re.compile(r'<(file|current_file)(\s+relative_path=")([^"]*)(">)([^<]*)(</\1>)')


def fix_relative_paths(text, batch_dir):
    n = [0]

    def repl(m):
        tag, pre, old_rel, mid, abs_path, close = m.groups()
        if not abs_path.startswith("/"):
            return m.group(0)
        new_rel = os.path.relpath(abs_path, batch_dir)
        if new_rel != old_rel:
            n[0] += 1
        return f"<{tag}{pre}{new_rel}{mid}{abs_path}{close}"

    return _RELPATH_RE.sub(repl, text), n[0]


def matched_files(root):
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = [d for d in dirnames if d not in SKIP_DIRS]
        for fn in filenames:
            if fn in INCLUDE_NAMES or os.path.splitext(fn)[1] in INCLUDE_EXTS:
                yield os.path.join(dirpath, fn)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default=ROOT, help="repo root to scan (default: %(default)s)")
    ap.add_argument("--old", action="append", default=[], help="OLD prefix (repeatable; pair with --new)")
    ap.add_argument("--new", action="append", default=[], help="NEW prefix (repeatable; pair with --old)")
    ap.add_argument("--dry-run", action="store_true", help="print counts, write nothing")
    ap.add_argument("--no-fix-relpaths", action="store_true",
                    help="do not recompute relative_path attributes in .mzbatch files")
    a = ap.parse_args()

    if a.old or a.new:
        if len(a.old) != len(a.new):
            sys.exit(f"--old given {len(a.old)} times but --new {len(a.new)} times; they must pair up")
        maps = list(zip(a.old, a.new))
    else:
        maps = list(DEFAULTS)

    # Longest OLD first, so a shorter prefix never clobbers a longer one containing it.
    maps.sort(key=lambda m: len(m[0]), reverse=True)

    root = os.path.abspath(a.root)
    print(("DRY RUN: " if a.dry_run else "") + f"repointing under {root}")
    for old, new in maps:
        print(f"  map: {old}\n    -> {new}")
    print()

    grand = 0
    files_changed = 0
    relpath_fixes = 0
    for path in sorted(matched_files(root)):
        with open(path, "r", encoding="utf-8", newline="") as fh:
            text = fh.read()
        orig = text
        total = 0
        per_map = []
        for old, new in maps:
            n = text.count(old)
            if n:
                text = text.replace(old, new)
                total += n
                per_map.append(f"{n}x {os.path.basename(old)}")
        nrp = 0
        if not a.no_fix_relpaths and path.endswith(".mzbatch"):
            text, nrp = fix_relative_paths(text, os.path.dirname(os.path.abspath(path)))
            relpath_fixes += nrp
        if total or nrp:
            grand += total
            files_changed += 1
            rel = os.path.relpath(path, root)
            parts = list(per_map)
            if nrp:
                parts.append(f"{nrp} relpath fixed")
            print(f"  {total:5d}  {rel}   ({', '.join(parts)})")
            if not a.dry_run and text != orig:
                with open(path, "w", encoding="utf-8", newline="") as fh:
                    fh.write(text)

    print()
    verb = "would be" if a.dry_run else "were"
    print(f"{grand} prefix replacement(s) + {relpath_fixes} relative_path fix(es) "
          f"across {files_changed} file(s) {verb} made.")
    if a.dry_run:
        print("Re-run without --dry-run to apply.")


if __name__ == "__main__":
    main()
