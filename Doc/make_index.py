#!/usr/bin/env python3
"""Minimal makeindex replacement, for the TeX distributions without it (tectonic, conda-forge).
usage: make_index.py X.idx [X.ind]     (X.ind defaults to the name of X.idx with .ind)
Same input and output as `makeindex X.idx` with the default style: levels `a!b!c`, sort key `key@text`,
encapsulation `|cmd`, ranges `|(` `|)`, cross references `|see{x}`, quote `"`; letters, digits, symbols groups."""
import re
import sys

ROMAN = "ivxlcdm"
# order of the page kinds, as makeindex page_precedence "rnaRA": roman, arabic, alpha, ROMAN, ALPHA
def page_kind(p):
    if re.fullmatch(r"[ivxlcdm]+", p): return 0
    if re.fullmatch(r"\d+", p): return 1
    if re.fullmatch(r"[a-z]", p): return 2
    if re.fullmatch(r"[IVXLCDM]+", p): return 3
    if re.fullmatch(r"[A-Z]", p): return 4
    return 5

def roman_value(s):
    v = {"i": 1, "v": 5, "x": 10, "l": 50, "c": 100, "d": 500, "m": 1000}
    t = [v[c] for c in s.lower()]
    return sum(-a if a < b else a for a, b in zip(t, t[1:] + [0]))

def page_value(p):
    k = page_kind(p)
    if k == 1: return int(p)
    if k in (0, 3): return roman_value(p)
    if k in (2, 4): return ord(p.lower()) - 96
    return 0

def split_unquoted(s, sep):
    """Splits at the `sep` not preceded by the quote character (the quote is kept)."""
    out, cur, i = [], "", 0
    while i < len(s):
        if s[i] == '"' and i + 1 < len(s):
            cur += s[i:i + 2]; i += 2
        elif s[i] == sep:
            out.append(cur); cur = ""; i += 1
        else:
            cur += s[i]; i += 1
    out.append(cur)
    return out

def unquote(s):
    return re.sub(r'"(.)', r"\1", s)

def parse(line):
    m = re.fullmatch(r"\\indexentry\{(.*)\}\{([^{}]*)\}\s*", line.rstrip("\n"))
    if not m: return None
    key, page = m.group(1), m.group(2)
    parts = split_unquoted(key, "|")
    keypart, encap = parts[0], "|".join(parts[1:])
    levels = []
    for lev in split_unquoted(keypart, "!"):
        at = split_unquoted(lev, "@")
        sortk, actual = (at[0], at[1]) if len(at) > 1 else (at[0], at[0])
        levels.append((unquote(sortk), unquote(actual)))
    return levels, encap, page

def char_class(c):
    if not c.isascii(): return 3   # makeindex works on bytes: after the ASCII letters
    if c.isalpha(): return 2
    if c.isdigit(): return 1
    return 0

def sort_key(levels):
    # symbols < digits < letters, case-insensitive first, then upper case before lower case
    return [(tuple((char_class(c), c.lower()) for c in s), tuple(not c.isupper() for c in s)) for s, _ in levels]

def group_of(levels):
    c = levels[0][0][:1]
    return c.upper() if c.isascii() and c.isalpha() else ""   # digits and symbols make one group

def main():
    src = sys.argv[1]
    dst = sys.argv[2] if len(sys.argv) > 2 else re.sub(r"\.idx$", "", src) + ".ind"
    entries = []
    for line in open(src, encoding="utf-8", errors="surrogateescape"):
        e = parse(line)
        if e: entries.append(e)
    # one item per full key; pages merged
    items = {}
    for levels, encap, page in entries:
        k = tuple(levels)
        items.setdefault(k, []).append((encap, page))
    keys = sorted(items, key=lambda k: sort_key(list(k)))
    out = ["\\begin{theindex}\n\n"]
    prev_levels, prev_group = [], None
    for k in keys:
        levels = list(k)
        g = group_of(levels)
        if prev_group is not None and g != prev_group:
            out.append("\n  \\indexspace\n\n")
        prev_group = g
        # parent levels not yet written
        depth = 0
        while depth < len(levels) - 1 and depth < len(prev_levels) and levels[depth] == prev_levels[depth]:
            depth += 1
        for d in range(depth, len(levels) - 1):
            out.append(item_line(d, levels[d][1], ""))
        out.append(item_line(len(levels) - 1, levels[-1][1], format_pages(items[k])))
        prev_levels = levels
    out.append("\n\\end{theindex}\n")
    open(dst, "w", encoding="utf-8", errors="surrogateescape").write("".join(out))

LINE_MAX, INDENT = 72, "\t\t"   # default style of makeindex: lines wrapped after 72 characters, then indented by 2 tabs (16)

def item_line(depth, text, pages):
    line = "  " * (depth + 1) + "\\" + "sub" * depth + "item " + text
    for k, page in enumerate(pages):
        piece = ", " if k == 0 else ""
        if k > 0 and len(line.split("\n")[-1].replace("\t", " " * 8)) + len(page) >= LINE_MAX:
            line += "\n" + INDENT
        line += piece + page + (", " if k + 1 < len(pages) else "")
    return line + "\n"

def format_pages(plist):
    # explicit ranges |( ... |) are collapsed to first--last, then pages sorted, doubles removed
    plain, opened = [], {}
    for encap, page in plist:
        if encap.startswith("("):
            opened[encap[1:]] = page; continue
        if encap.startswith(")"):
            start = opened.pop(encap[1:], page)
            plain.append((encap[1:], start, page)); continue
        plain.append((encap, page, page))
    plain.sort(key=lambda t: (page_kind(t[1]), page_value(t[1]), t[0]))
    uniq = []
    for t in plain:
        if (t[0], t[1], t[2]) not in uniq: uniq.append(t)
    # implicit ranges: 3 consecutive pages or more with the same encapsulation
    res, i = [], 0
    while i < len(uniq):
        j = i
        while (j + 1 < len(uniq) and uniq[j][1] == uniq[j][2] and uniq[j + 1][1] == uniq[j + 1][2]
               and uniq[j + 1][0] == uniq[i][0] and page_kind(uniq[j + 1][1]) == page_kind(uniq[i][1])
               and page_kind(uniq[i][1]) in (0, 1, 3)
               and page_value(uniq[j + 1][1]) == page_value(uniq[j][1]) + 1):
            j += 1
        enc, a, b = uniq[i][0], uniq[i][1], uniq[j][2]
        if j - i >= 2: b = uniq[j][1]
        # makeindex quirk: two consecutive pages stay in a single encapsulation, "5, 6"
        sep = ", " if j - i == 1 else "--"
        res.append(wrap(enc, a if a == b else a + sep + b))
        i = j + 1
    return res

def wrap(encap, page):
    return "\\%s{%s}" % (encap, page) if encap else page

if __name__ == "__main__":
    main()
