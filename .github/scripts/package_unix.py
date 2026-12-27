#!/usr/bin/env python3
"""Stages the redistributable tree MMVII/ on Linux or macOS: binary, the shared libraries of the conda environment it uses,
resources, PROJ data. The binary and the libraries find each other by a relative rpath (bin/ -> ../lib), so the tree can be
moved anywhere; only the system libraries (glibc, libSystem) are left outside.
usage: package_unix.py <checkout> <conda-prefix> <out-dir>      (Linux needs patchelf, macOS needs the Xcode command line tools)"""
import platform
import re
import shutil
import subprocess
import sys
from pathlib import Path

from licenses import write_licenses

root, prefix, out = (Path(a).resolve() for a in sys.argv[1:4])
LINUX = platform.system() == "Linux"
dest = out / "MMVII"
shutil.rmtree(dest, ignore_errors=True)
(dest / "bin").mkdir(parents=True)
(dest / "lib").mkdir()
shutil.copy2(root / "bin" / "MMVII", dest / "bin")


def run(*cmd):
    return subprocess.run([str(c) for c in cmd], check=True, capture_output=True, text=True).stdout


def deps_linux(f):
    """Libraries of the conda environment needed by f (ldd resolves them through the rpath of f, then of the environment)."""
    found = []
    for line in run("ldd", f).splitlines():
        m = re.match(r"\s*(\S+) => (/\S+)", line)
        if m and Path(m.group(2)).resolve().is_relative_to(prefix):
            found.append(Path(m.group(2)))
    return found


def deps_macos(f):
    """Dylibs of the conda environment referenced by f, as @rpath/name, absolute or relative to the environment."""
    found = []
    for line in run("otool", "-L", f).splitlines()[1:]:
        name = line.split()[0]
        if name.startswith("@rpath/"):
            cand = prefix / "lib" / name[len("@rpath/"):]
        else:
            cand = Path(name)
        if cand.exists() and cand.resolve().is_relative_to(prefix):
            found.append(cand)
    return found


deps = deps_linux if LINUX else deps_macos
# plugins of GDAL (JPEG2000): loaded at run time, so no binary references them; MMVII points GDAL_DRIVER_PATH to them
(dest / "lib" / "gdalplugins").mkdir()
originals = list((prefix / "lib" / "gdalplugins").glob("*JP2OpenJPEG.*"))
plugins = [Path(shutil.copy2(f, dest / "lib" / "gdalplugins")) for f in originals]
assert plugins, "JPEG2000 plugin of GDAL not found (package libgdal-jp2openjpeg)"

# closure of the dependencies; a library is copied under the name it is asked for (soname), not its versioned file name
# (the plugins are read where they are in the environment: their dependencies are not found from the copy)
todo, done = [dest / "bin" / "MMVII"] + originals, {}
while todo:
    f = todo.pop()
    for lib in deps(f):
        if lib.name not in done:
            shutil.copy2(lib.resolve(), dest / "lib" / lib.name)   # resolve(): the real file, so no dangling symlink
            done[lib.name] = lib
            todo.append(dest / "lib" / lib.name)
print(len(done), "libraries copied")

# relative rpaths: binary -> ../lib, libraries -> their own directory
if LINUX:
    run("patchelf", "--set-rpath", "$ORIGIN/../lib", dest / "bin" / "MMVII")
    for f in (dest / "lib").iterdir():
        if f.is_file():
            run("patchelf", "--set-rpath", "$ORIGIN", f)
    for f in plugins:
        run("patchelf", "--set-rpath", "$ORIGIN/..", f)
else:
    def retarget(f, rpath):
        have = []
        for line in run("otool", "-l", f).splitlines():
            m = re.match(r"\s*path (\S+) \(offset", line)
            if m and prefix.as_posix() in m.group(1):
                run("install_name_tool", "-delete_rpath", m.group(1), f)
            elif m:
                have.append(m.group(1))
        if rpath not in have:   # add_rpath fails on a duplicate
            run("install_name_tool", "-add_rpath", rpath, f)
        run("codesign", "--force", "--sign", "-", f)   # arm64 refuses a binary whose signature was invalidated
    retarget(dest / "bin" / "MMVII", "@executable_path/../lib")
    for f in (dest / "lib").iterdir():
        # the install name (-id) is only used when linking: libraries are found through @rpath
        if f.is_file():
            retarget(f, "@loader_path")
    for f in plugins:
        retarget(f, "@loader_path/..")

for d in ("MMVII-LocalParameters", "MMVII-RessourceDir", "MMVII-TestDir", "bash-completion"):
    shutil.copytree(root / d, dest / d, ignore=shutil.ignore_patterns("Tmp", "MMVII-LogFile.txt", "MMVII-Tmp-Dir-Glob"))
shutil.copy2(root / "README.md", dest)
# PROJ finds its data in ../share/proj relative to its library: no environment variable needed
shutil.copytree(prefix / "share" / "proj", dest / "share" / "proj")
write_licenses(dest / "licenses", root, [prefix], list(done) + [f.name for f in plugins])
