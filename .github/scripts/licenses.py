#!/usr/bin/env python3
"""licenses/ directory of the binary redistributions: MMVII, the code it includes, and the conda packages whose files are
redistributed (license texts, versions, addresses of the sources), read in the conda environment of the build.
Imported by package_unix.py and package_zip.py; run by itself, adds it to wheels already repaired:
usage: licenses.py <checkout> <wheel>... --prefix <conda-env> [--prefix <env>] [--extra <package>]"""
import argparse, base64, hashlib, json, re, shutil, tempfile, zipfile
from pathlib import Path

# code of other authors compiled in MMVII: its notice is at the top of one of its files
NOTICES = {"SIFT": "src/TiePointExtraction/sift.hpp", "ANN": "src/TiePointExtraction/ANN/ANN.h",
           "MarketIO": "src/TestLibsExtern/MarketIO.h", "happly": "src/Mesh/happly.h", "delaunator": "src/Geom2D/Delaunay.cpp"}
# linked statically: no file of theirs is found among the shared libraries
STATIC = ["libpdal-e57"]
BINARY = re.compile(r"\.(so(\.\d+)*|dylib|dll|pyd)$", re.I)


def key(name):
    """file name without the hash that auditwheel, delocate and delvewheel insert"""
    return re.sub(r"-[0-9a-f]{8,32}(?=\.)", "", name).lower()


def packages(prefixes):
    for prefix in prefixes:
        for meta in sorted(Path(prefix, "conda-meta").glob("*.json")):
            yield json.loads(meta.read_text(encoding="utf-8"))


def find_packages(prefixes, names, extra):
    """packages owning the files `names` or listed in `extra`; also returns the names without owner"""
    wanted, found, owned = {key(n) for n in names}, {}, set()
    for d in packages(prefixes):
        hit = {key(Path(f).name) for f in d.get("files", []) if "site-packages" not in f} & wanted
        if hit or d["name"] in extra:
            found.setdefault(d["name"], d)
            owned |= hit
    for n in sorted(set(extra) - set(found)):
        print(f"::warning::licenses: package {n} is not in the environment")
    return found, sorted(wanted - owned)


def source_urls(info):
    """addresses of the sources: the `source:` section of the recipe kept in the package"""
    for name in ("recipe/rendered_recipe.yaml", "recipe/meta.yaml", "recipe/recipe.yaml"):
        f = info / name
        if not f.is_file():
            continue
        urls, indent = set(), None
        for line in f.read_text(encoding="utf-8", errors="replace").splitlines():
            head = re.match(r"(\s*)source:\s*$", line)
            if head:
                indent = len(head.group(1))
                continue
            if indent is None or not line.strip():
                continue
            depth = len(line) - len(line.lstrip())
            if depth < indent or (depth == indent and not line.lstrip().startswith("-")):
                indent = None   # end of the section
                continue
            urls.update(re.findall(r"(?:https?|git)://[^\s'\"]+", line))
        if urls:
            return sorted(urls)
    return []


def notice(source):
    """copyright and license comment of a source file: its first /* */ block with a copyright, else its leading // lines"""
    text = source.read_text(encoding="utf-8", errors="replace")
    block = re.search(r"/\*(?:(?!\*/).)*?Copyright.*?\*/", text, re.S)
    head = block.group(0) if block else re.split(r"^#", text, maxsplit=1, flags=re.M)[0]
    if "Copyright" not in head:
        raise SystemExit(f"licenses: no copyright notice found in {source}")
    return head.strip() + "\n"


def write_licenses(out, checkout, prefixes, names, extra=()):
    """creates <out>/ for the redistributed files `names`"""
    out, checkout = Path(out), Path(checkout)
    (out / "MMVII").mkdir(parents=True)
    shutil.copy2(checkout / "LICENSE.md", out / "MMVII")
    readme = (checkout / "README.md").read_text(encoding="utf-8")
    part = re.search(r"^# License$.*?(?=^# |\Z)", readme, re.M | re.S)   # lists the code included in MMVII
    if part:
        (out / "MMVII" / "included-code.md").write_text(part.group(0), encoding="utf-8")
    for name, source in NOTICES.items():
        (out / "MMVII" / f"{name}-notice.txt").write_text(notice(checkout / source), encoding="utf-8")
    for eigen in (checkout / "ExternalInclude").glob("eigen-*"):
        (out / eigen.name).mkdir()
        for f in eigen.glob("COPYING.*"):
            shutil.copy2(f, out / eigen.name)
        shutil.copy2(eigen / "COPYING.LGPL", out / "MMVII" / "ANN-LGPL-2.1.txt")
        gpl3 = eigen / "COPYING.GPL"

    found, unknown = find_packages(prefixes, names, list(STATIC) + list(extra))
    text = ["Third party software redistributed with MMVII, from conda-forge (https://conda-forge.org).",
            "One directory per package holds its license texts. The package (url) also holds its build recipe.", ""]
    for name, d in sorted(found.items()):
        info = Path(d["extracted_package_dir"]) / "info"
        if not info.is_dir():
            raise SystemExit(f"licenses: {info} not found (conda package cache removed?)")
        about = json.loads((info / "about.json").read_text(encoding="utf-8")) if (info / "about.json").is_file() else {}
        label = f"{name}-{d['version']}"
        texts = info / "licenses"
        if texts.is_dir():
            shutil.copytree(texts, out / label)
        # some packages (the GCC runtime) only install their texts in share/licenses
        for f in (f for f in d.get("files", []) if f.startswith("share/licenses/")):
            (out / label).mkdir(exist_ok=True)
            shutil.copy2(info.parent / f, out / label / Path(f).name)
        if "GCC-exception" in (d.get("license") or ""):   # the exception completes the GPL 3, give both
            (out / label).mkdir(exist_ok=True)
            shutil.copy2(gpl3, out / label / "COPYING.GPL-3")
        text.append(label)
        text.append(f"  license : {d.get('license') or about.get('license') or 'not stated'}")
        for title, value in (("home", about.get("home")), ("development", about.get("dev_url")), ("package", d.get("url"))):
            if value:
                text.append(f"  {title} : {', '.join(value) if isinstance(value, list) else value}")
        text += [f"  source : {u}" for u in source_urls(info)]
        if not (out / label).is_dir():
            text.append("  (no license text in the conda package)")
        text.append("")
    if unknown:
        print("::warning::licenses: no conda package found for " + ", ".join(unknown))
        text += ["Files without conda package (system runtime):"] + [f"  {n}" for n in unknown]
    (out / "README.txt").write_text("\n".join(text) + "\n", encoding="utf-8")
    print(f"licenses: {len(found)} packages in {out}")


def add_to_wheel(wheel, checkout, prefixes, extra):
    """adds <dist-info>/licenses/ to a repaired wheel and lists the new files in its RECORD"""
    wheel = Path(wheel)
    with zipfile.ZipFile(wheel) as src, tempfile.TemporaryDirectory() as tmp:
        record = next(n for n in src.namelist() if n.endswith(".dist-info/RECORD"))
        distinfo = record.rsplit("/", 1)[0]
        names = [Path(n).name for n in src.namelist() if BINARY.search(n) and not Path(n).name.startswith("_MMVII")]
        lic = Path(tmp) / "licenses"
        write_licenses(lic, checkout, prefixes, names, extra)
        lines = src.read(record).decode().splitlines()
        new = Path(tmp) / wheel.name
        with zipfile.ZipFile(new, "w", zipfile.ZIP_DEFLATED) as dst:
            for info in src.infolist():
                if info.filename != record:
                    dst.writestr(info, src.read(info), compress_type=zipfile.ZIP_DEFLATED)
            for f in sorted(p for p in lic.rglob("*") if p.is_file()):
                arc, data = f"{distinfo}/licenses/{f.relative_to(lic).as_posix()}", f.read_bytes()
                dst.writestr(arc, data, compress_type=zipfile.ZIP_DEFLATED)
                digest = base64.urlsafe_b64encode(hashlib.sha256(data).digest()).rstrip(b"=").decode()
                lines.append(f"{arc},sha256={digest},{len(data)}")
            dst.writestr(record, "\n".join(lines) + "\n")
        shutil.move(new, wheel)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("checkout")
    ap.add_argument("wheels", nargs="+")
    ap.add_argument("--prefix", action="append", required=True)
    ap.add_argument("--extra", action="append", default=[])
    a = ap.parse_args()
    for w in a.wheels:
        add_to_wheel(w, a.checkout, a.prefix, a.extra)
