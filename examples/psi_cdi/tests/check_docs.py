#!/usr/bin/env python3
"""check_docs.py: every number in the psi-CDI docs against its source.

usage: python3 check_docs.py [--root DIR] [-v] [doc.md ...]

A number's source is an HTML comment placed right after it:

    0.0290 <!-- src: logs/gate/envelope/scores/v110/rk_h64_g0p5.json#atT.E_r -->

The tag binds to the last number before it on the same line (after any earlier tag). Forms:

    PATH#a.b.c          a key in a JSON file (a .case file is JSON); list items by index
    PATH#line:TEXT      the first line of PATH containing TEXT must hold a number that matches
    PATH                any number in PATH matches (loose; old-doc citations only)
    <sha>:PATH[#...]    the same, in `git show <sha>:PATH` (an old commit)
    paper:P[#line:TEXT] PDF page P of the paper's text cache (PAPER_CACHE below)
    =EXPR; a=SRC; ...   a derived number: EXPR in the names a, b, ... each bound to one source above
    SRC!abs  SRC!neg  SRC!pct  SRC!inv     applied to the source value (|x|, -x, 100x, 1/x)
    SRC!last  SRC!pick=K  only the last (the K-th, from 0; negative counts from the end) number of a #line: match

PATH is relative to --root (default: this checkout's examples/psi_cdi; the gate records sit in its gitignored
logs/, so point --root at the checkout that holds them; repeat --root to search several, in order). A printed number matches when the source, rounded to
the printed digits (mantissa digits for a x 10^e or e-notation), equals it.

`TBD` in place of a number keeps its tag: it is listed, with the source's value if the file exists by now.

A table preceded by `<!-- results: labels=K -->` is a results table: every cell after the first K columns that
holds a number must carry a tag. Numbers outside results tables without a tag are counted (-v lists them).

Exit 1 on a mismatch, an unresolvable tag (other than a TBD), or an untagged number in a results table.
"""
import argparse
import glob
import json
import math
import os
import re
import subprocess
import sys
from decimal import Decimal, ROUND_HALF_EVEN, ROUND_HALF_UP

HERE = os.path.dirname(os.path.abspath(__file__))
PSI = os.path.dirname(HERE)
REPO = os.path.dirname(os.path.dirname(PSI))

TAG = re.compile(r"<!--\s*src:\s*(.*?)\s*-->")
NUM = re.compile(
    r"(?P<m>-?\d+(?:\.\d+)?)\s*\\times\s*10\^\{?(?P<e1>[-+]?\d+)\}?"
    r"|(?<![\w.^{])10\^\{?(?P<e2>[-+]?\d+)\}?"
    r"|(?<![\w.^{])(?P<p>-?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)(?!\.\d|[A-Za-z0-9])"
    r"|(?P<tbd>\bTBD\b)")
SHA = re.compile(r"^([0-9a-f]{7,40}):(.*)$")
#: pdftotext -layout of Saini & Tomboulides (JCP 2026); gitignored, local (.claude/agents/paper-lookup.md)
PAPER_CACHE = ".claude/cache/saini_tomboulides_2026.txt"
RESULTS = re.compile(r"<!--\s*results(?::\s*labels=(\d+))?\s*-->")


def nums(text):
    """NUM matches, with a LaTeX command glued to a digit (\\approx37, \\pm230) separated first."""
    return NUM.finditer(re.sub(r"(\\[A-Za-z]+)(?=[-\d])", r"\1 ", text))


def printed(m):
    """(mantissa Decimal, exponent, text) of a NUM match, or None for TBD."""
    if m.group("tbd"):
        return None
    if m.group("m") is not None:
        return Decimal(m.group("m")), int(m.group("e1")), m.group(0)
    if m.group("e2") is not None:
        return Decimal(1), int(m.group("e2")), m.group(0)
    p = m.group("p")
    if "e" in p.lower():
        mant, ex = re.split("[eE]", p)
        return Decimal(mant), int(ex), p
    return Decimal(p), 0, p


def matches(pr, v):
    mant, ex, _ = pr
    if v is None or isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v):
        return False
    q = Decimal(1).scaleb(mant.as_tuple().exponent)
    x = Decimal(repr(float(v))).scaleb(-ex)
    return any(x.quantize(q, rounding=r) == mant for r in (ROUND_HALF_EVEN, ROUND_HALF_UP))


class Sources:
    def __init__(self, roots):
        self.roots = roots
        self.cache = {}

    def text(self, spec):
        if spec in self.cache:
            return self.cache[spec]
        m = SHA.match(spec)
        if spec.startswith("paper:"):
            p = os.path.join(REPO, PAPER_CACHE)
            pages = open(p, errors="replace").read().split("\f") if os.path.isfile(p) else None
            n = int(spec[6:])
            t = pages[n - 1] if pages and 0 < n <= len(pages) else None
        elif m:
            r = subprocess.run(["git", "-C", REPO, "show", f"{m.group(1)}:{m.group(2)}"],
                               capture_output=True, text=True)
            t = r.stdout if r.returncode == 0 else None
        else:
            ps = [os.path.join(r, spec) for r in self.roots if os.path.isfile(os.path.join(r, spec))]
            t = open(ps[0], errors="replace").read() if ps else None
        self.cache[spec] = t
        return t

    def values(self, src):
        """The candidate numbers a source allows, or raises LookupError."""
        mods = src.split("!")
        src, mods = mods[0].strip(), [x.strip() for x in mods[1:]]
        path, _, key = src.partition("#")
        t = self.text(path)
        if t is None:
            raise LookupError(f"no file {path}")
        if key.startswith("line:"):
            needle = key[5:]
            line = next((l for l in t.splitlines() if needle in l), None)
            if line is None:
                raise LookupError(f"no line with {needle!r} in {path}")
            vals = numbers_in(line)
        elif key:
            try:
                d = json.loads(t)
            except ValueError:
                raise LookupError(f"{path} is not JSON")
            for k in key.split("."):
                if isinstance(d, list):
                    d = d[int(k)]
                elif isinstance(d, dict) and k in d:
                    d = d[k]
                else:
                    raise LookupError(f"no key {key} in {path}")
            vals = [d]
        else:
            vals = numbers_in(t)
        for mo in [m for m in mods if m == "last" or m.startswith("pick=")]:
            k = -1 if mo == "last" else int(mo[5:])
            vals = vals[k:k + 1] if k != -1 else vals[-1:]
        mods = [m for m in mods if m != "last" and not m.startswith("pick=")]
        out = []
        for v in vals:
            if not isinstance(v, (int, float)) or isinstance(v, bool):
                continue
            for mo in mods:
                v = {"abs": abs, "neg": lambda a: -a, "pct": lambda a: 100.0 * a,
                     "inv": lambda a: 1.0 / a}[mo](v)
            out.append(v)
        if not out:
            raise LookupError(f"no number at {src}")
        return out

    def resolve(self, body):
        """Candidate values for a tag body."""
        if body.startswith("="):
            parts = [x.strip() for x in body[1:].split(";")]
            expr, binds = parts[0], parts[1:]
            env = {}
            for b in binds:
                name, _, s = b.partition("=")
                v = self.values(s.strip())
                if len(v) != 1:
                    raise LookupError(f"derived input {name} needs one value, has {len(v)}")
                env[name.strip()] = v[0]
            return [eval(expr, {"abs": abs, "sqrt": math.sqrt, "log": math.log, "exp": math.exp, "ceil": math.ceil}, env)]
        return self.values(body)


def numbers_in(text):
    out = []
    for m in nums(text):
        pr = printed(m)
        if pr is not None:
            out.append(float(pr[0].scaleb(pr[1])))
    return out


def strip_tags(s):
    return TAG.sub("", s)


def check(doc, src, verbose):
    fails, tbds, untagged, ntags = [], [], [], 0
    lines = open(doc).read().splitlines()
    in_results, labels, fence, header, carry = False, 1, False, False, ""
    for i, line in enumerate(lines, 1):
        if line.lstrip().startswith("```"):
            fence = not fence
            continue
        if fence:
            continue
        r = RESULTS.search(line)
        if r:
            in_results, labels, header = True, int(r.group(1) or 1), True
            continue
        is_row = line.lstrip().startswith("|")
        if in_results and not is_row and line.strip():
            in_results = False
        # each tag binds to the last number between the previous tag and itself
        pos = 0
        for t in TAG.finditer(line):
            ntags += 1
            seg = line[pos:t.start()]
            pos = t.end()
            ms = list(nums(seg))
            if not ms and pos == t.end() and t.start() == len(line) - len(line.lstrip()):
                ms = list(nums(carry))  # the number ended the previous line
            if not ms:
                fails.append(f"{doc}:{i}: tag with no number before it: {t.group(1)}")
                continue
            pr = printed(ms[-1])
            try:
                vals = src.resolve(t.group(1))
            except (LookupError, ValueError, SyntaxError, NameError, ZeroDivisionError, KeyError,
                    IndexError) as e:
                if pr is None:
                    tbds.append(f"{doc}:{i}: TBD ({t.group(1)}): not yet available ({e})")
                else:
                    fails.append(f"{doc}:{i}: {ms[-1].group(0)}: unresolved: {e}")
                continue
            if pr is None:
                tbds.append(f"{doc}:{i}: TBD ({t.group(1)}): source now gives {vals[0]!r}")
            elif not any(matches(pr, v) for v in vals):
                shown = ", ".join(repr(v) for v in vals[:4]) + (" ..." if len(vals) > 4 else "")
                fails.append(f"{doc}:{i}: printed {pr[2]} but {t.group(1)} gives {shown}")
        carry = line[pos:] if TAG.search(line) else line
        # untagged numbers
        if in_results and is_row and header:
            header = False
        elif in_results and is_row and not re.match(r"^\s*\|[\s:|-]+\|\s*$", line):
            cells = line.strip().strip("|").split("|")
            for k, c in enumerate(cells):
                if k < labels:
                    continue
                if any(nums(re.sub(r"`[^`]*`", "", strip_tags(c)))) and not TAG.search(c):
                    fails.append(f"{doc}:{i}: untagged number in a results table, column {k + 1}: "
                                 f"{c.strip()}")
        else:
            rest = strip_tags(line)
            if not TAG.search(line) and any(m.group("p") or m.group("m") for m in nums(rest)):
                untagged.append(f"{doc}:{i}: {line.strip()[:100]}")
    return fails, tbds, untagged, ntags


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--root", action="append", default=[],
                    help="where tag paths resolve; repeat for several, tried in order (default: %s)" % PSI)
    ap.add_argument("-v", action="store_true", help="list numbers outside results tables that carry no tag")
    ap.add_argument("docs", nargs="*")
    a = ap.parse_args()
    docs = a.docs or ([os.path.join(REPO, "CLAUDE.md")]
                      + [os.path.join(PSI, f) for f in ("README.md", "METHOD.md", "NEXT_SESSION.md")]
                      + sorted(glob.glob(os.path.join(PSI, "*", "README.md"))))
    src = Sources([os.path.abspath(r) for r in a.root] or [PSI])
    F, T, U, N = [], [], [], 0
    for d in docs:
        if not os.path.isfile(d):
            F.append(f"{d}: missing")
            continue
        f, t, u, n = check(d, src, a.v)
        F += f
        T += t
        U += u
        N += n
    rel = lambda s: s.replace(REPO + os.sep, "")
    for s in T:
        print("TBD  ", rel(s))
    if a.v:
        for s in U:
            print("NOTAG", rel(s))
    for s in F:
        print("FAIL ", rel(s))
    print(f"{N} tags in {len(docs)} docs: {N - len(T) - len(F)} match, {len(F)} failures, {len(T)} TBD; "
          f"{len(U)} lines with an untagged number outside results tables")
    sys.exit(1 if F else 0)


if __name__ == "__main__":
    main()
