#!/usr/bin/env python3
"""Take out of Solvent text each radius seed that repeats the radius stated (#1925).

    k := circle(center: o) hint(r: c)     k := circle(center: o)
    radius(c) k                       ->  radius(c) k
    radius(c) (a := arc hint(r: c))   ->  radius(c) (a := arc)
    k := radius(c) circle hint(r: c)  ->  k := radius(c) circle

A radius the document states is its own seed, so the clause says the number a second time.  One is
taken out only where

  - the seed is the radius's own expression, the same text but for its spaces (`hint(r: 25)` beside
    `radius(25mm)` is said, with --near, and left),
  - what states it is an equation: no claim, and no bound,
  - and both stand in one body: of one component, under the same `when`, `ring` or `repeat`.

A document (.sv) is rewritten whole, its comments left; of a page (.md) the fenced code is.

    scripts/stated_radius_seeds.py            the examples and the library
    scripts/stated_radius_seeds.py FILE...    these files
    --check    change nothing, and fail where something would change
    --near     also list the seeds left whose element states another text
"""
import argparse
import glob
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NAME = r"[A-Za-z_]\w*"
SEED = re.compile(r"[ \t]*\bhint\(\s*r:")


def blanked(text):
    """`text` with its comments and strings spaces, every offset kept."""
    return re.sub(r'//[^\n]*|"[^"\n]*"', lambda m: " " * len(m.group()), text)


def closing(code, at):
    """The offset past the bracket that closes the one at `at`."""
    depth = 0
    for k in range(at, len(code)):
        depth += (code[k] in "([{") - (code[k] in ")]}")
        if depth == 0:
            return k + 1
    return len(code)


def bodies(code):
    """For each offset, the blocks around it, by where each opens: an `in` block is the body it
    stands in."""
    out, stack = [], []
    for k, c in enumerate(code):
        if c == "}" and stack:
            stack.pop()
        out.append(tuple(b for b in stack if b is not None))
        if c == "{":
            head = re.split(r"[\n{}]", code[:k])[-1]
            stack.append(None if re.match(r"\s*in\b", head) else k)
    return out


def same(a, b):
    squeezed = [re.sub(r"\s+", "", x) for x in (a, b)]
    return squeezed[0] == squeezed[1]


def element(code, seed):
    """What the clause at `seed` trails: its name (None, unnamed) and where its text starts."""
    at = seed
    while True:
        head = code[:at].rstrip()
        # back over an argument list, and the name of what it is of
        if head.endswith(")"):
            depth, k = 0, len(head)
            while k:
                k -= 1
                depth += (head[k] == ")") - (head[k] == "(")
                if depth == 0:
                    break
            at = k
            continue
        m = re.search(r"(?:^|(?<=[^\w.]))(circle|arc)$", head)
        if not m:
            return None
        head = head[:m.start()]
        # the prefix words before it, `radius(c) circle`: what it states there
        words = re.search(r"(?:\b" + NAME + r"(?:\((?:[^()\n]|\((?:[^()\n]|\([^()\n]*\))*\))*\))?\s*)*$",
                          head)
        start = words.start()
        named = re.search(r"(" + NAME + r")\s*:=\s*$", head[:start])
        return (named.group(1) if named else None, named.start() if named else start, start)


def stated(code, where, name, body, start, prefix):
    """The texts of the radii stated of an element, by equations of its own body."""
    found = []
    for m in re.finditer(r"(?<![\w.])radius\(", code):
        end = closing(code, m.end() - 1)
        text = code[m.end():end - 1]
        if re.match(r"\s*(<|>)", text) or ".." in text or where[m.start()] != body:
            continue
        line = code[code.rfind("\n", 0, m.start()) + 1:m.start()]
        if re.search(r"\bclaim\b", line):
            continue
        # another prefix word may stand between: `radius(r) normal(n) k`
        on = re.match(r"\s*(?:" + NAME + r"\([^()\n]*\)\s*)*(\(?)\s*(" + NAME + r")?", code[end:])
        here = prefix <= m.start() < start + len(name or "") + 1 or end <= start <= end + on.end()
        operand = name is not None and on.group(2) == name and not on.group(1) \
            and not re.match(r"\s*(?::=|[.\[(])", code[end + on.end():])
        wraps = on.group(1) and end + on.start(1) < start + 1 <= end + on.end() + 1
        if operand or wraps or here:
            found.append(text)
    return found


def rewrite(text, near):
    """`text` without the seeds its radii repeat, how many, and `near` given those left."""
    code = blanked(text)
    where = bodies(code)
    cuts = []
    for m in SEED.finditer(code):
        opened = code.index("(", m.start())
        end = closing(code, opened)
        seed = code[m.end():end - 1]
        if "," in seed:
            continue
        of = element(code, m.start())
        if of is None:
            continue
        name, start, prefix = of
        said = stated(code, where, name, where[m.start()], start, prefix)
        if any(same(s, seed) for s in said):
            cuts.append((m.start(), end))
        elif said:
            near.append((text.count("\n", 0, m.start()) + 1, seed.strip(), said))
    for a, b in reversed(cuts):
        text = text[:a] + text[b:]
    return text, len(cuts)


def page(text, near):
    """`rewrite` of a page's fenced code."""
    n = 0

    def block(m):
        nonlocal n
        new, k = rewrite(m.group(2), near)
        n += k
        return m.group(1) + new + m.group(3)
    return re.sub(r"(?ms)^( *```[^\n]*\n)(.*?)(^ *```)", block, text), n


def main(args):
    said = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    said.add_argument("--check", action="store_true", help=argparse.SUPPRESS)
    said.add_argument("--near", action="store_true", help=argparse.SUPPRESS)
    said.add_argument("files", nargs="*", help=argparse.SUPPRESS)
    args = said.parse_args(args)
    check, show, files = args.check, args.near, args.files
    if not files:
        files = [f for d in ("rust/examples", "rust/lib")
                 for f in glob.glob(os.path.join(ROOT, d, "**", "*.sv"), recursive=True)]
    total = 0
    for f in sorted(files):
        with open(f, encoding="utf-8", newline="") as h:
            text = h.read()
        near = []
        new, n = (page if f.endswith(".md") else rewrite)(text, near)
        name = os.path.relpath(f, ROOT)
        for line, seed, radii in near if show else []:
            print(f"{name}:{line}: left `hint(r: {seed})`, stated radius({'), radius('.join(radii)})")
        if not n:
            continue
        total += n
        print(f"{name}: {n}")
        if not check:
            with open(f, "w", encoding="utf-8", newline="") as h:
                h.write(new)
    print(f"{total} seeds {'to take' if check else 'taken'} out")
    return 1 if check and total else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
