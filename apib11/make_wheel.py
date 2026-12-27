#!/usr/bin/env python3
"""Makes a wheel of the python module of MMVII from the files of a build (standard library only).
Run with the python the module was built for: the tags of the wheel come from it.

  --kind local       module + MMVII.py + _MMVII_root.py (path of the MMVII checkout and its bin/MMVII): works
                     as long as the checkout and the conda environment of the build exist (tests, development)
  --kind portable    like standalone, but the binaries are left as built (strip only) and the data of PROJ and GDAL of
                     the conda environment are added (mmvii_data/share): the shared libraries are then bundled by
                     auditwheel (Linux), delocate (macOS) or delvewheel (Windows), run afterwards (CI)
  --kind standalone  module, MMVII.py, and mmvii_data/ (bin/MMVII, MMVII-RessourceDir, MMVII-LocalParameters),
                     without the checkout. The shared libraries are NOT in the wheel: the rpath of the module and
                     of the binary is made relative to the conda environment where the wheel is installed
                     (Linux, patchelf), and mmvii-runtime.txt lists the conda packages that environment needs.
"""
import argparse, base64, csv, hashlib, io, json, os, shutil, subprocess, sys, sysconfig, tempfile, zipfile
from pathlib import Path

NAME = "MMVII"


def tags():
    tag = f"cp{sys.version_info.major}{sys.version_info.minor}"
    plat = sysconfig.get_platform().replace("-", "_").replace(".", "_")
    return tag, tag, plat


def sha256_b64(data):
    return "sha256=" + base64.urlsafe_b64encode(hashlib.sha256(data).digest()).rstrip(b"=").decode()


class Wheel:
    def __init__(self, path, distinfo):
        self.zip = zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED, compresslevel=6)
        self.distinfo = distinfo
        self.records = []

    def add_bytes(self, arcname, data, mode=0o644):
        info = zipfile.ZipInfo(arcname, date_time=(2020, 1, 1, 0, 0, 0))  # fixed date: reproducible
        info.external_attr = (mode | 0o100000) << 16
        info.compress_type = zipfile.ZIP_DEFLATED
        self.zip.writestr(info, data)
        self.records.append((arcname, sha256_b64(data), len(data)))

    def add_file(self, arcname, path, mode=None):
        if mode is None:
            mode = 0o755 if os.access(path, os.X_OK) else 0o644
        self.add_bytes(arcname, Path(path).read_bytes(), mode)

    def add_tree(self, arcdir, srcdir):
        for p in sorted(Path(srcdir).rglob("*")):
            if p.is_file() and p.name != "MMVII-LogFile.txt":
                self.add_file(f"{arcdir}/{p.relative_to(srcdir).as_posix()}", p)

    def close(self):
        out = io.StringIO()
        w = csv.writer(out, lineterminator="\n")
        for r in self.records:
            w.writerow(r)
        w.writerow((f"{self.distinfo}/RECORD", "", ""))
        self.zip.writestr(f"{self.distinfo}/RECORD", out.getvalue())
        self.zip.close()


def run(cmd):
    subprocess.run(cmd, check=True)


def prepared(path, tmp, strip, patchelf, rpath):
    """copy of a binary with debug info removed and a relative rpath"""
    dst = Path(tmp) / Path(path).name
    shutil.copy2(path, dst)
    if strip:
        run([strip, str(dst)])
    if patchelf and rpath:
        run([patchelf, "--force-rpath", "--set-rpath", rpath, str(dst)])
    return dst


def conda_runtime_spec(prefix, files):
    """conda packages that own the shared libraries of the environment loaded by `files` (ldd), as 'name=version' lines,
    plus python and numpy: what `conda create --file` needs to make an environment able to run the wheel"""
    prefix = str(Path(prefix).resolve())
    libs = set()
    for f in files:
        if "gdalplugins" in str(f):
            libs.add(os.path.relpath(f, prefix))
        out = subprocess.run(["ldd", str(f)], capture_output=True, text=True, check=True).stdout
        for line in out.splitlines():
            if "=>" in line:
                p = line.split("=>")[1].split("(")[0].strip()
                if p.startswith(prefix + "/"):
                    libs.add(os.path.relpath(os.path.realpath(p), prefix))
                    libs.add(os.path.relpath(p, prefix))
    owners = {}
    for meta in Path(prefix, "conda-meta").glob("*.json"):
        d = json.loads(meta.read_text())
        hit = libs.intersection(d.get("files", []))
        if hit:
            owners[d["name"]] = d["version"]
    lines = [f"python={sys.version_info.major}.{sys.version_info.minor}", "numpy"]
    lines += [f"{n}={v}" for n, v in sorted(owners.items()) if n != "python"]
    return "\n".join(lines) + "\n"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--kind", choices=["local", "standalone", "portable"], required=True)
    ap.add_argument("--version", required=True)
    ap.add_argument("--module", required=True, help="_MMVII*.so built")
    ap.add_argument("--pyfile", required=True, help="MMVII.py")
    ap.add_argument("--root", required=True, help="MMVII checkout")
    ap.add_argument("--binary", required=True, help="bin/MMVII built")
    ap.add_argument("--out", required=True, help="directory of the wheel")
    ap.add_argument("--install", help="python to install the wheel in (pip install --force-reinstall)")
    ap.add_argument("--strip", help="strip command (standalone, portable)")
    ap.add_argument("--patchelf", help="patchelf command (standalone, Linux)")
    ap.add_argument("--conda-prefix", help="conda environment of the build: mmvii-runtime.txt (standalone), data of PROJ/GDAL (portable)")
    a = ap.parse_args()

    standalone = a.kind == "standalone"
    portable = a.kind == "portable"
    if standalone and sys.platform.startswith("linux") and not (a.patchelf and os.path.exists(a.patchelf)):
        sys.exit("make_wheel: a standalone wheel needs patchelf on Linux: cmake -UAPIB11_PATCHELF <builddir>, then ninja apib11_wheel")
    if standalone and not sys.platform.startswith("linux"):
        sys.exit("make_wheel: standalone wheel implemented on Linux only for now")
    version = a.version + ("+local" if a.kind == "local" else "")
    py, abi, plat = tags()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    for old in out.glob("*.whl"):
        old.unlink()
    distinfo = f"{NAME.lower()}-{version}.dist-info"
    wheel_path = out / f"{NAME.lower()}-{version}-{py}-{abi}-{plat}.whl"

    try:
        build_wheel(a, standalone, portable, version, py, abi, plat, wheel_path, distinfo)
    except BaseException:
        wheel_path.unlink(missing_ok=True)  # never leave a partial wheel
        raise
    print(f"Wheel ({a.kind}): {wheel_path} ({wheel_path.stat().st_size / 1e6:.0f} MB)")

    if standalone and a.conda_prefix:
        spec = out / "mmvii-runtime.txt"
        spec.write_text(conda_runtime_spec(a.conda_prefix, [a.module, a.binary] + gdal_plugins(a.conda_prefix)))
        print(f"Conda packages needed by the wheel: {spec}")

    if a.install:
        run([a.install, "-m", "pip", "install", "--force-reinstall", "--no-deps", str(wheel_path)])


def gdal_plugins(prefix):
    """plugins of GDAL that MMVII needs (JPEG2000): loaded at run time, not seen by ldd nor by the repair tools"""
    found = [f for d in ("lib", "Library/lib") for f in (Path(prefix) / d / "gdalplugins").glob("*JP2OpenJPEG.*")]
    if not found:
        print("make_wheel: no JPEG2000 plugin of GDAL in the environment (package libgdal-jp2openjpeg)")
    return found


def build_wheel(a, standalone, portable, version, py, abi, plat, wheel_path, distinfo):
    with tempfile.TemporaryDirectory() as tmp:
        w = Wheel(wheel_path, distinfo)
        module = Path(a.module)
        if standalone:
            # site-packages is <env>/lib/pythonX.Y/site-packages: the libraries of the env are 2 levels up
            mod = prepared(module, tmp, a.strip, a.patchelf, "$ORIGIN/../..")
            w.add_file(module.name, mod, 0o755)
            sub = Path(tmp) / "bin"
            sub.mkdir()
            binary = prepared(a.binary, sub, a.strip, a.patchelf, "$ORIGIN/../../../..")
            w.add_file("mmvii_data/bin/" + Path(a.binary).name, binary, 0o755)
            w.add_tree("mmvii_data/MMVII-RessourceDir", Path(a.root) / "MMVII-RessourceDir")
            w.add_tree("mmvii_data/MMVII-LocalParameters", Path(a.root) / "MMVII-LocalParameters")
        elif portable:
            # no rpath change: the repair tool of the platform bundles the libraries afterwards
            w.add_file(module.name, prepared(module, tmp, a.strip, None, None), 0o755)
            sub = Path(tmp) / "bin"
            sub.mkdir()
            w.add_file("mmvii_data/bin/" + Path(a.binary).name, prepared(a.binary, sub, a.strip, None, None), 0o755)
            w.add_tree("mmvii_data/MMVII-RessourceDir", Path(a.root) / "MMVII-RessourceDir")
            w.add_tree("mmvii_data/MMVII-LocalParameters", Path(a.root) / "MMVII-LocalParameters")
            if a.conda_prefix:  # PROJ and GDAL data (MMVII.py sets PROJ_DATA and GDAL_DATA to them)
                for lib in ("proj", "gdal"):
                    for base in ("Library/share", "share"):
                        d = Path(a.conda_prefix) / base / lib
                        if d.is_dir():
                            w.add_tree(f"mmvii_data/share/{lib}", d)
                            break
                for f in gdal_plugins(a.conda_prefix):  # the repair tool bundles their libraries too
                    w.add_file("mmvii_data/lib/gdalplugins/" + f.name, f, 0o755)
        else:
            w.add_file(module.name, module, 0o755)
            w.add_bytes("_MMVII_root.py", f"root = {str(Path(a.root).resolve())!r}\n".encode())
        w.add_file("MMVII.py", a.pyfile)
        kind_txt = {"standalone": "standalone (shared libraries of the conda environment)",
                    "portable": "portable (shared libraries bundled by the repair tool of the platform)",
                    "local": "local (checkout and build environment of the build)"}[a.kind]
        w.add_bytes(f"{distinfo}/METADATA", (
            "Metadata-Version: 2.1\n"
            f"Name: {NAME}\nVersion: {version}\n"
            "Summary: MicMac v2 Python API\nAuthor: IGN\n"
            f"Requires-Python: >={sys.version_info.major}.{sys.version_info.minor}\n"
            f"Requires-Dist: numpy\nDescription-Content-Type: text/plain\n\nWheel kind: {kind_txt}\n").encode())
        w.add_bytes(f"{distinfo}/WHEEL", (
            "Wheel-Version: 1.0\nGenerator: apib11/make_wheel.py\nRoot-Is-Purelib: false\n"
            f"Tag: {py}-{abi}-{plat}\n").encode())
        w.add_bytes(f"{distinfo}/top_level.txt", b"MMVII\n_MMVII\n")
        w.close()


if __name__ == "__main__":
    main()
