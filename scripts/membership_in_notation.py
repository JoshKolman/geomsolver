#!/usr/bin/env python3
"""Rewrite Solvent text from `p coincident l` to `p in l` (#1922).

    p coincident l, l a line, a circle, an arc, a curve, an axis, a plane, a face -> p in l
    p coincident(t == 0.4) l                 -> p in(t == 0.4) l
    p @ l                                    -> p in l
    P coincident p, P a plane, p a point     -> p in P
    l coincident P, l a line or an axis      -> l in P
    every q in l: …, l a line                -> every q in std.sets.Segment(l.p1, l.p2): …

`coincident` stays between two like things: two points, two lines or axes.  Each name's kind is
read off the declaration nearest it (before it, else after), a member's (`leg.foot`) off what any
document declares by that name.  A statement whose kinds cannot be told is left as it stands and
printed, for a hand to settle: the language refuses the ones that must change.  Running it again
over text already rewritten changes nothing.

    scripts/membership_in_notation.py FILE...   rewrite in place: a document (.sv) whole, its
                                                comments too, a Rust file's string literals and
                                                doc comments, a page's (.md) code
"""
import functools
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

NAME = r"[A-Za-z_][A-Za-z_0-9]*"
STEP = r"(?:\.[A-Za-z_][A-Za-z_0-9]*|\[[^\]\n]*\])"
REF = NAME + STEP + "*"
ARGS = r"\((?:[^()\n]|\((?:[^()\n]|\([^()\n]*\))*\))*\)"
DRAWN = ("line", "circle", "arc", "spline", "curve", "axis", "plane", "face", "envelope", "meshing",
         "path", "trace")
KINDS = ("point", "frame", "solid", "set") + DRAWN
# what a member is of anything that has one
MEMBERS = {"start": "point", "end": "point", "p1": "point", "p2": "point", "center": "point",
           "origin": "point", "mid": "point", "u": "axis", "v": "axis", "n": "axis"}
DATUMS = {"std.front": "plane", "std.top": "plane", "std.side": "plane", "std.x": "axis",
          "std.y": "axis", "std.z": "axis", "std.origin": "point"}
# the letters the pages and the comments write a kind by, where nothing there declares one
SPOKEN = {"p": "point", "q": "point", "m": "point", "a": "point", "b": "point", "l": "line",
          "l1": "line", "l2": "line", "P": "plane", "c": "circle", "k": "circle", "w": "arc",
          "s": "spline", "ax": "axis"}
LINES = ("line", "axis")

WARN = []


SAID = re.compile(r"(" + NAME + r"(?:\.\w+)*)(" + ARGS + r")?[ \t]*")


def drawn_word(text, at):
    """The kind declared at `at`, past the words that say something of it:
    `rim := radius(5mm) circle(center: c)`."""
    while True:
        m = SAID.match(text, at)
        if not m or not m.group(1):
            return None
        if m.group(1) in KINDS:
            return m.group(1)
        at = m.end()


@functools.lru_cache(maxsize=None)
def declarations(text):
    """Every name `text` declares, each with where and its kind."""
    out = {}

    def add(name, at, kind):
        out.setdefault(name, []).append((at, kind))
    kinds = "|".join(KINDS)
    for m in re.finditer(r"\b(" + NAME + r")\s*:=\s*", text):
        kind = drawn_word(text, m.end())
        if kind:
            add(m.group(1), m.start(), kind)
    # a formal, and a chain's link
    for m in re.finditer(r"\b(" + NAME + r"):\s*(" + kinds + r")\b", text):
        add(m.group(1), m.start(), m.group(2))
    for m in re.finditer(r"(?<![.:\w] )\b(line|arc|spline|point) (" + NAME + r")\b(?=\s*(?:\(|->))",
                         text):
        if m.group(2) not in ("in", "hint", "at", "over", "tangent", "class"):
            add(m.group(2), m.start(), m.group(1))
    # a set, and an instance: neither is drawn
    for m in re.finditer(r"\b(" + NAME + r")\s*:=\s*(?:std\.sets\.|\{\s*" + NAME + r"\s*\|)", text):
        add(m.group(1), m.start(), "set")
    # and the point a set binds
    for m in re.finditer(r"\{\s*(" + NAME + r")\s*\|", text):
        add(m.group(1), m.start(), "point")
    for places in out.values():
        places.sort()
    return out


class Kinds:
    def __init__(self, text, corpus, spoken):
        self.own = declarations(text)
        self.corpus = corpus
        self.spoken = spoken

    def of(self, ref, at):
        """The kind of what `ref` names where it is read, `at`; `None` where nothing tells it."""
        if ref in DATUMS:
            return DATUMS[ref]
        # which of a ring's it is makes no odds: `si[(2 * k + 1) * quarter]`
        ref = re.sub(r"\[[^\]]*\]", "", ref)
        # written in place: `line(m, n)`, `std.sets.Segment(a, b)`
        if "(" in ref:
            head = ref[:ref.index("(")]
            return head if head in DRAWN else "set"
        parts = [p for p in ref.split(".") if p]
        name = parts[-1]
        if len(parts) > 1:
            if name in MEMBERS:
                return MEMBERS[name]
            found = {k for _, k in self.own.get(name, [])} or self.corpus.get(name, set())
            return self.one(found)
        # in prose a letter means what the prose means by it, whatever a sample beside it names so
        if name in self.spoken:
            return self.spoken[name]
        places = self.own.get(name)
        if places:
            before = [k for a, k in places if a <= at]
            return before[-1] if before else places[0][1]
        return None

    @staticmethod
    def one(found):
        if len(found) == 1:
            return next(iter(found))
        # which of the drawn kinds it is makes no odds, a line's or an axis's being like
        if found and all(k in LINES for k in found):
            return "line"
        if found and all(k in DRAWN and k not in LINES for k in found):
            return "curve"
        return None


WORD = re.compile(r"(?P<a>" + REF + r")(?P<s1>\s+)(?P<word>coincident(?P<args>" + ARGS + r")?|@)"
                  r"(?P<s2>\s+|\s*(?=" + NAME + r"))(?P<b>(?:std\.sets\.\w+|line|circle|arc|spline|curve)" + ARGS + "|" + REF + ")")

EVERY = re.compile(r"(?P<head>\b(?:every|some) " + NAME + r" in )(?P<l>" + REF + r"):")


def rewrite(code, where, spoken, base="", offset=0, quiet=False):
    """`code`'s relations rewritten, its names' kinds read in `base` (itself, where none)."""
    kinds = Kinds(base or code, CORPUS, spoken)

    def one(m):
        a, b, args = m.group("a"), m.group("b"), m.group("args") or ""
        if a.split(".")[0] in ("is", "are", "be", "claim") or b in ("with", "as", "and", "at", "by"):
            return m.group(0)
        at = offset + m.start()
        ka, kb = kinds.of(a, at), kinds.of(b, at + len(m.group(0)))
        said = lambda word: a + m.group("s1") + word + args + (m.group("s2") or " ") + b
        # a point read in a moving frame, or at an instant: two points
        if "under:" in args or re.match(r"\s+at\b", code[m.end():]):
            return m.group(0)
        if "sense:" in args:
            return m.group(0)
        if ka in ("frame",) + DRAWN and kb == "point":
            return b + m.group("s1") + "in" + args + (m.group("s2") or " ") + a
        if kb in ("set",) or ka == "point" and kb in DRAWN or ka in LINES and kb == "plane":
            return said("in")
        if ka == "point" and kb == "point" or ka in LINES + ("path",) and kb in LINES:
            return m.group(0)
        # a place on it is said of a line or a curve alone (an instant, `X coincident(t == 90deg) x`,
        # of two points)
        if re.search(r"\bt in|\blag (?:==|in)|about:", args):
            return said("in")
        # its right operand alone tells a point's from a line's
        if ka is None and kb in ("circle", "arc", "spline", "curve", "face", "path", "envelope",
                                 "meshing", "trace"):
            return said("in")
        if not quiet:
            WARN.append(f"{where}: {m.group(0)}  ({a}: {ka}, {b}: {kb})")
        return m.group(0)
    def whole(m):
        """What holds of the points of a line drawn is of the piece drawn, its segment."""
        if kinds.of(m.group("l"), offset + m.start()) != "line":
            return m.group(0)
        l = m.group("l")
        return f"{m.group('head')}std.sets.Segment({l}.p1, {l}.p2):"
    return EVERY.sub(whole, WORD.sub(one, code))


def document(text, where):
    """A document: its code, and the code its comments write."""
    out, at = [], 0
    code = re.sub(r"//[^\n]*", lambda m: " " * len(m.group(0)), text)
    for line in text.splitlines(keepends=True):
        cut = line.find("//")
        head, tail = (line, "") if cut < 0 else (line[:cut], line[cut:])
        was = head
        head = rewrite(head, where, {}, code, at)
        # a comment set off in its column keeps it
        if tail and head != was and was.endswith("  "):
            head = head.rstrip().ljust(len(was) - 2) + "  "
        tail = rewrite(tail, where + " (comment)", {}, code, at + cut) if tail else ""
        out.append(head + tail)
        at += len(line)
    return "".join(out)


def rust(text, where):
    """A Rust file: its strings, and what its comments write in backticks."""
    # a string's `\\n` is no letter of the name after it
    plain = text.replace("\\n", "\x01\x02")
    return rewrite(plain, where, {}, plain).replace("\x01\x02", "\\n")


def page(text, where):
    """A page: its fenced blocks, each read alone, and what it writes in backticks."""
    def block(m):
        return m.group(1) + rewrite(m.group(2), where, SPOKEN) + m.group(3)

    def tick(m):
        return "`" + rewrite(m.group(1), where, SPOKEN, text, m.start()) + "`"
    parts = re.split(r"(^```[^\n]*\n.*?^```$)", text, flags=re.S | re.M)
    for i, part in enumerate(parts):
        if part.startswith("```"):
            parts[i] = re.sub(r"\A(```[^\n]*\n)(.*?)(```)\Z", block, part, flags=re.S)
        else:
            parts[i] = re.sub(r"`([^`]*)`", tick, part)
    return "".join(parts)


def corpus():
    """What any document declares by a name, by the name: what a member of an instance is."""
    out = {}
    for top in ("rust/lib", "rust/examples"):
        for folder, _, files in os.walk(os.path.join(ROOT, top)):
            for f in files:
                if f.endswith(".sv"):
                    with open(os.path.join(folder, f)) as h:
                        code = re.sub(r"//[^\n]*", "", h.read())
                    for name, places in declarations(code).items():
                        out.setdefault(name, set()).update(k for _, k in places)
    return out


CORPUS = {}


def main(paths):
    CORPUS.update(corpus())
    for path in paths:
        with open(path) as h:
            text = h.read()
        by = {".rs": rust, ".md": page}.get(os.path.splitext(path)[1], document)
        new = by(text, os.path.relpath(path, ROOT))
        if new != text:
            with open(path, "w") as h:
                h.write(new)
            print("rewrote", os.path.relpath(path, ROOT))
    for w in WARN:
        print("left:", w)


if __name__ == "__main__":
    main(sys.argv[1:])
