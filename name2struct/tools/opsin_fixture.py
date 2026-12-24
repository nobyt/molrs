#!/usr/bin/env python3
"""Build the OPSIN oracle fixture for name2struct (needs a JVM; tests do not).

Usage (from the workspace root):
    python3 name2struct/tools/opsin_fixture.py [--jar PATH]

Names: every name in corpus/names.jsonl.gz plus name2struct/tests/data/extra_names.txt.
Each name is parsed by OPSIN (one JVM, stdin batch) and written as
{"name": ..., "opsin": SMILES or ""} to $NAME2STRUCT_OPSIN
(default ~/.cache/name2struct/opsin.jsonl.gz). The file is OPSIN output and is
deliberately kept OUT of the repository; tests/opsin_gate.rs skips when it is absent.
"" means OPSIN could not parse the name; the gate skips those.
"""
import argparse
import gzip
import json
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DEFAULT_JAR = os.path.join(ROOT, "..", "smiles2iupac", "opsin-cli-2.9.0-jar-with-dependencies.jar")


def load_names():
    names = []
    seen = set()
    with gzip.open(os.path.join(ROOT, "corpus", "names.jsonl.gz"), "rt") as f:
        for line in f:
            n = json.loads(line)["name"]
            if n not in seen:
                seen.add(n)
                names.append(n)
    extra = os.path.join(ROOT, "name2struct", "tests", "data", "extra_names.txt")
    with open(extra) as f:
        for line in f:
            n = line.strip()
            if n and not n.startswith("#") and n not in seen:
                seen.add(n)
                names.append(n)
    return names


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jar", default=os.environ.get("OPSIN_JAR", DEFAULT_JAR))
    args = ap.parse_args()
    names = load_names()
    # OPSIN prints exactly one line per input line (empty on failure).
    proc = subprocess.run(
        ["java", "-jar", args.jar, "-osmi"],
        input="\n".join(names) + "\n",
        capture_output=True,
        text=True,
        check=True,
    )
    out = proc.stdout.split("\n")
    if len(out) < len(names):
        sys.exit(f"OPSIN returned {len(out)} lines for {len(names)} names")
    path = os.environ.get("NAME2STRUCT_OPSIN") or os.path.expanduser("~/.cache/name2struct/opsin.jsonl.gz")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    ok = 0
    with gzip.open(path, "wt") as f:
        for n, s in zip(names, out):
            s = s.strip()
            ok += bool(s)
            f.write(json.dumps({"name": n, "opsin": s}) + "\n")
    print(f"{path}: {len(names)} names, OPSIN parsed {ok}")


if __name__ == "__main__":
    main()
