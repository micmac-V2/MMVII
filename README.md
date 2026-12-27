# MicMac v2 (MMVII)

**Table of Contents**
- [Description](#description)
- [Getting Started](#getting-started)
- [Using the binaries](#using-the-binaries)
	- [Linux](#linux-binaries)
	- [macOS](#macos-binaries)
	- [Windows](#windows-binaries)
	- [Documentation (PDF)](#documentation-pdf)
- [Python API (wheels)](#python-api-wheels)
- [Running MMVII from a container image](#running-mmvii-from-a-container-image)
	- [Docker](#docker)
	- [Singularity / Apptainer](#singularity--apptainer)
	- [Command completion in your own shell](#command-completion-in-your-own-shell)
	- [Making your own MMVII Docker image](#making-your-own-mmvii-docker-image)
- [Appendix: building MMVII](#appendix-building-mmvii)
	- [Prerequisites](#prerequisites)
	- [Building on Linux](#building-on-linux)
	- [Building on macOS](#building-on-macos)
	- [Building on Windows](#building-on-windows)
	- [Updating the conda environment](#updating-the-conda-environment)
	- [Building the documentation](#building-the-documentation)
	- [Building the Python API](#building-the-python-api)
	- [Building in a container image](#building-in-a-container-image)
	- [Build options](#build-options)
- [License](#license)
- [Useful links](#useful-links)


# Description
**[MicMac](https://github.com/micmacIGN/micmac)** is a free open-source photogrammetry solution developed at (**[IGN](https://www.ign.fr/)**) - French Mapping Agency - since 2003.
This repository contains the second version named **MMVII**, in development since 2020, aimed at facilitating external contributions and being more maintainable in the long term.

# Getting Started
**MMVII** is a command line tool with a somewhat specific syntax. Learn how to use it on the Wiki:
[https://github.com/micmac-V2/MMVII/wiki](https://github.com/micmac-V2/MMVII/wiki)

# Using the binaries

Nothing has to be compiled or installed: each archive carries MMVII, the libraries it needs, its data and its documentation.
Download it, extract it where you want, add its `bin` directory to your `PATH`.

| System | Download | Requires |
|---|---|---|
| Linux | [mmvii_linux_x86_64.tar.gz](https://github.com/micmac-v2/MMVII/releases/download/Linux_MMVII_build/mmvii_linux_x86_64.tar.gz) | x86-64, glibc 2.28 or newer (tested on Ubuntu 20.04 to 26.04) |
| macOS | [mmvii_macos_arm64.tar.gz](https://github.com/micmac-v2/MMVII/releases/download/macOS_MMVII_build/mmvii_macos_arm64.tar.gz) | Apple silicon, macOS 11 or newer |
| Windows | [mmvii_windows.zip](https://github.com/micmac-v2/MMVII/releases/download/Windows_MMVII_build/mmvii_windows.zip) | 64-bit Windows 10 or newer |

Each archive extracts to a directory `MMVII/`:

| Content | What it is |
|---|---|
| `bin/` | `MMVII` (on Windows also the graphical front end `vMMVII`) |
| `Doc/Doc2007_a4.pdf` | the documentation |
| `MMVII-RessourceDir/HelpByCmd/*.pdf` | detailed help of some commands |
| `bash-completion/` | command completion |
| `licenses/` | licenses of MMVII and of the libraries it carries |

Keep the directories of `MMVII/` together: MMVII finds its data next to its `bin` directory.

## Linux binaries

```bash
cd ~                       # or any directory
curl -LO https://github.com/micmac-v2/MMVII/releases/download/Linux_MMVII_build/mmvii_linux_x86_64.tar.gz
tar xzf mmvii_linux_x86_64.tar.gz
export PATH="$HOME/MMVII/bin:$PATH"
MMVII Bench 1              # self test: ends with "Bench is successful."
```

**Command completion** (`<TAB>` on command names, argument names and values) needs `python3`; with bash it also needs
`bash-completion` (installed by default on Ubuntu, else `sudo apt install python3 bash-completion`).
With bash, add to `~/.bashrc`, then open a new terminal:

```bash
export PATH="$HOME/MMVII/bin:$PATH"
. "$HOME/MMVII/bash-completion/mmvii-completion"
```

With zsh, add to `~/.zshrc` (see [Completion with zsh](#completion-with-zsh)):

```bash
export PATH="$HOME/MMVII/bin:$PATH"
. "$HOME/MMVII/bash-completion/mmvii-completion.zsh"
```

## macOS binaries

```bash
cd ~
curl -LO https://github.com/micmac-v2/MMVII/releases/download/macOS_MMVII_build/mmvii_macos_arm64.tar.gz
tar xzf mmvii_macos_arm64.tar.gz
export PATH="$HOME/MMVII/bin:$PATH"
MMVII Bench 1
```

Add the `export PATH` line to `~/.zshrc` to keep it. The binaries are not signed by Apple: if the archive was downloaded with a web
browser and macOS refuses to run MMVII, remove the quarantine mark with `xattr -dr com.apple.quarantine ~/MMVII`.

**Command completion**, with zsh (the shell of macOS): install `python3` if needed (`xcode-select --install` provides one),
then add to `~/.zshrc` and open a new terminal:

```bash
export PATH="$HOME/MMVII/bin:$PATH"
. "$HOME/MMVII/bash-completion/mmvii-completion.zsh"
```

### Completion with zsh

If your `~/.zshrc` calls `compinit`, source the file **after** it (`compinit` forgets the completions declared before); else
the file calls it. For zsh, `[` is a globbing character: without
precaution, `MMVII Command Arg=[a,b]` stops with *no matches found*. The file therefore defines `alias MMVII='noglob MMVII'`,
so that brackets reach MMVII, as they do with bash. As a consequence zsh no longer expands `*` on an `MMVII` command line
(MMVII reads its patterns itself). Without the completion file, quote the arguments holding brackets: `'Arg=[a,b]'`.

## Windows binaries

In a PowerShell window:

```powershell
cd C:\pgms                 # any directory you can write in, preferably not "C:\Program Files"
curl.exe -LO https://github.com/micmac-v2/MMVII/releases/download/Windows_MMVII_build/mmvii_windows.zip
tar -xf mmvii_windows.zip
C:\pgms\MMVII\bin\MMVII.exe Bench 1
```

Add `C:\pgms\MMVII\bin` to the `PATH` environment variable (**Advanced system settings**). `vMMVII.exe`, in the same directory,
helps writing command lines. If SmartScreen blocks a file downloaded with a web browser, unblock the `.zip` in its properties
before extracting it.

**Command completion** works in a bash such as [Git Bash](https://git-scm.com/), with Python 3.7 or newer installed. Add to
`~/.bash_profile` (adapt the paths):

```bash
export PATH="/c/Python/Python312:/c/pgms/MMVII/bin:$PATH"
. /c/pgms/MMVII/bash-completion/mmvii-completion
```

## Documentation (PDF)

The documentation of the latest build (work in progress) is in every archive (`MMVII/Doc/Doc2007_a4.pdf`) and can be downloaded
alone: **[Doc2007_a4.pdf](https://github.com/micmac-V2/MMVII/releases/download/MMVII_Documentation/Doc2007_a4.pdf)**.

# Python API (wheels)

A wheel carries the module, the libraries it needs, an `MMVII` binary and its data: it needs neither conda nor MMVII installed.
There is one wheel per system and per Python version, **3.10 to 3.15**. The commands below ask your Python for its version
(`cp312` for 3.12) to build the name of the file; `pip` installs it directly from its address, preferably in a virtual
environment. With another Python version (3.9 of the Xcode tools, 3.14...) the download fails: make the environment with a
supported one (`python3.12 -m venv ...`). The files of each system are listed on the linked release pages.

**Linux** (x86-64, glibc 2.28 or newer: Ubuntu 20.04, Debian 10 and later), [files](https://github.com/micmac-v2/MMVII/releases/tag/Linux_MMVII_APIPY):

```bash
python3 -m venv mmvii-env && . mmvii-env/bin/activate
PY=$(python -c "import sys; print('cp%d%d' % sys.version_info[:2])")
pip install numpy https://github.com/micmac-v2/MMVII/releases/download/Linux_MMVII_APIPY/mmvii-0.0.3-$PY-$PY-manylinux_2_28_x86_64.whl
```

**macOS** (Apple silicon, macOS 11 or newer), [files](https://github.com/micmac-v2/MMVII/releases/tag/macOS_MMVII_APIPY):

```bash
python3 -m venv mmvii-env && . mmvii-env/bin/activate
PY=$(python -c "import sys; print('cp%d%d' % sys.version_info[:2])")
pip install numpy https://github.com/micmac-v2/MMVII/releases/download/macOS_MMVII_APIPY/mmvii-0.0.3-$PY-$PY-macosx_11_0_arm64.whl
```

**Windows** (64-bit), in PowerShell, [files](https://github.com/micmac-v2/MMVII/releases/tag/Windows_MMVII_APIPY):

```powershell
py -3.12 -m venv mmvii-env
mmvii-env\Scripts\Activate.ps1
$PY = python -c "import sys; print('cp%d%d' % sys.version_info[:2])"
pip install numpy "https://github.com/micmac-v2/MMVII/releases/download/Windows_MMVII_APIPY/mmvii-0.0.3-$PY-$PY-win_amd64.whl"
```

A small example, on all systems (`example.py`):

```python
import numpy as np
import MMVII

m = MMVII.Matrixr(3, 3, MMVII.ModeInitImage.eMIA_MatrixId)    # 3x3 identity matrix
a = np.array(m, copy=False)                                   # numpy view, no copy
print(a)

im = MMVII.Im2Di((64, 48), MMVII.ModeInitImage.eMIA_Null)     # 64x48 integer image, filled with 0
im.toFile('black.tif')
print(MMVII.Im2Di.fromFile('black.tif').sz())                 # [64 48]
```

```bash
python example.py
```

`help(MMVII)` documents the module; more examples are in [apib11/examples](apib11/examples). Class names are the C++ ones without the
leading `c`, and methods start with a lower case letter.

# Running MMVII from a container image

A ready-to-use image containing a compiled **MMVII** is published for each version of
the `main` branch:

```
ghcr.io/micmac-v2/mmvii:latest
```

Nothing has to be compiled or installed: the image carries MMVII, its data directories
and all its libraries. It is a **Linux x86-64** image; on Windows and macOS it runs
through Docker Desktop.

The image is built for Docker, and converts to a Singularity/Apptainer image without
any change. 

## Docker

Get the image:

```sh
docker pull ghcr.io/micmac-v2/mmvii
```

Commands that need no data of yours require nothing else:

```sh
docker run --rm ghcr.io/micmac-v2/mmvii MMVII            # list the MMVII commands
docker run --rm ghcr.io/micmac-v2/mmvii MMVII Bench 1    # run the self tests
```

To work on **your own files**, the container must see them, run as **you**, and start
in the current directory:

```sh
docker run --rm -it \
	--user "$(id -u):$(id -g)" -e HOME="$HOME" \
	-v "$HOME:$HOME" -v "$PWD:$PWD" -w "$PWD" \
	ghcr.io/micmac-v2/mmvii MMVII <command> <arguments>
```

`--user` is optional: given none, the container drops root immediately and adopts the
owner of the directory named by `-w`, so it writes your files as you and never runs your
command as root. `-w "$PWD"` is what carries that identity — without it the container
starts in a directory of its own and falls back to an account that cannot write in your
files, and MMVII fails as soon as it writes its log file. Passing `--user` explicitly
remains valid, and is what the `MMVII` shell function of the next section does. Mounting
`$HOME` and passing `HOME` is what keeps your MMVII profile from one container to the
next; without them MMVII works in a temporary home, with its default settings. Mounting
the directories under **the same paths as on the host** means an absolute path
designates the same file on both sides.

That command line is too long to type repeatedly: see
[Command completion in your own shell](#command-completion-in-your-own-shell), which
turns it into a plain short `MMVII` command.

Without a command, the image opens an interactive **bash session, with the MMVII
command completion already enabled** — useful to chain several commands at the cost of
a single container:

```sh
docker run --rm -it \
	--user "$(id -u):$(id -g)" -e HOME="$HOME" \
	-v "$HOME:$HOME" -v "$PWD:$PWD" -w "$PWD" \
	ghcr.io/micmac-v2/mmvii
```

The prompt of that session displays `I have no name!`, because your user id is unknown
inside the image; this is only cosmetic.

## Singularity / Apptainer

Build the image once, from the published Docker image (replace `singularity` with
`apptainer` throughout if that is what you use):

```sh
singularity build mmvii.sif docker://ghcr.io/micmac-v2/mmvii:latest
```

Then run MMVII, from any directory:

```sh
singularity exec mmvii.sif MMVII            # list the MMVII commands
singularity exec mmvii.sif MMVII Bench 1    # run the self tests
singularity exec mmvii.sif MMVII <command> <arguments>
```

**Nothing has to be mounted and no user option is needed**: Singularity/Apptainer runs
as you, keeps the current directory and makes your home directory available, so paths
already designate the same files inside and outside. This is also why the read-only
image is enough — an image file is read only by construction.

Without a command, the image opens an interactive **bash session, with the MMVII
command completion already enabled**:

```sh
singularity run mmvii.sif
```

Use `run` and not `singularity shell`, which starts a bash that does not read its
initialisation files, and therefore has no completion.

## Command completion in your own shell

Optionally, `mmvii-bash-init` sets up your **own** bash — outside any container — so
that you no longer have to type a `docker run` or `singularity exec` command line. It:

- defines an **`MMVII` command**, which runs the container on the current directory,
	so that `MMVII Bench 1` or `MMVII <command> <arguments>` are enough;
- enables the **`<TAB>` command completion** of MMVII, on command names, argument
	names and argument values, exactly as if MMVII were installed on your system.

Nothing is installed on your system. Ask the image for the command to type:

```sh
docker run --rm ghcr.io/micmac-v2/mmvii mmvii-bash-init
singularity exec mmvii.sif mmvii-bash-init
```

It prints the command, which you then type — one line, with the image it came from
already filled in:

```sh
source <(docker run --rm ghcr.io/micmac-v2/mmvii mmvii-bash-init --emit)
source <(singularity exec mmvii.sif mmvii-bash-init --emit)
```

You can put that line in your `${HOME}/.bashrc` so that every new terminal is set up;
each one then starts one container, which takes about a second. Run it again after
updating the image, so that the completion follows the new version.

`MMVII` is defined as an exported bash function, so it is also available in the **bash
scripts** started from that shell, without their having to set anything up. It is not
available to a `/bin/sh` script, nor to a program calling `MMVII` directly; those must
use the full `docker run` or `singularity exec` command.

## Making your own MMVII Docker image

The published Docker image is the Linux redistribution of MMVII (binary, libraries and data) put on Ubuntu by
[.github/docker/Dockerfile](.github/docker/Dockerfile). You can make the same one, from the released archive or from your own
sources. Both need a checkout of MMVII (for the Dockerfile) and a directory holding the `MMVII/` tree to put in the image.

From the released archive:

```sh
mkdir mmvii-image && cd mmvii-image
curl -LO https://github.com/micmac-v2/MMVII/releases/download/Linux_MMVII_build/mmvii_linux_x86_64.tar.gz
tar xzf mmvii_linux_x86_64.tar.gz
cp <checkout>/.github/docker/Dockerfile .
docker build --build-arg MMVII_IMAGE=mmvii -t mmvii .
```

From your sources, built with the [build image](#building-in-a-container-image), in your checkout:

```sh
docker run --rm -v "$PWD:$PWD" -w "$PWD" build-mmvii mmvii-build
docker run --rm -v "$PWD:$PWD" -w "$PWD" build-mmvii \
	bash -c 'python .github/scripts/package_unix.py . "$CONDA_PREFIX" dist-unix'
cp .github/docker/Dockerfile dist-unix/
docker build --build-arg MMVII_IMAGE=mmvii -t mmvii dist-unix
```

Then use `mmvii` wherever this chapter says `ghcr.io/micmac-v2/mmvii`. `MMVII_IMAGE` is the name under which `mmvii-bash-init`
runs the image.

**Without building anything on your machine:** in a fork of MMVII on GitHub (with Actions enabled), push your sources to a
branch named `docker-<name>`:

```sh
git push <your-fork> my-branch:docker-test
```

GitHub then compiles them (Linux only), runs the tests and publishes the Docker image `ghcr.io/<owner>/mmvii-test`, without any
release. `<name>` must not contain `/`. If your fork is not named `MMVII`, the rest of its name is put in front: a fork `mm2`
publishes `mm2-mmvii-test`. The image is private at first: make it public in the settings of the package, or run
`docker login ghcr.io` before pulling it.

# Appendix: building MMVII

Only needed to develop MMVII or to use it where no binary fits.

## Prerequisites

- **[Git](https://git-scm.com/)** and **[Miniforge](https://github.com/conda-forge/miniforge)** (or micromamba).
- A network connection (conda packages; the LaTeX engine also fetches its files on first use).

The compilers (C++17), CMake, Ninja and the libraries (**[GDAL](https://gdal.org/)**, **[PROJ](https://proj.org/)**,
**[PDAL](https://pdal.io/)** and the **[libE57Format](https://github.com/asmaloney/libE57Format)** it brings) come from
**[conda-forge](https://conda-forge.org/)**, as listed in `environment.yml` (`environment-macos.yml` on macOS).
Only the core of GDAL and its JPEG2000 driver are installed, and the LGPL builds of libspatialite and libarchive, so that
the redistributions carry no GPL library.
This is the only supported source of the libraries, the same on every system and in the CI.

The conda environment of a build directory is recorded at its first configuration: later builds work outside the environment
(a new environment needs a new build directory).

The target **`full`** does the whole build: it generates the symbolic derivative code, then compiles. The binaries are written in
`bin/`. Test them with `bin/MMVII Bench 1`, which ends with "Bench is successful."

## Building on Linux
Tested on Ubuntu 24.04. No `apt` package is needed besides `git`.

```bash
git clone https://github.com/micmac-v2/MMVII.git
cd MMVII
conda env create -f environment.yml
conda activate mmvii
cmake -S . -B build -G Ninja
cmake --build build --target full
export PATH="$PWD/bin:$PATH"
```

With CMake 3.21 or newer, `cmake --preset relwithdebinfo` then `cmake --build --preset relwithdebinfo --target full` does the same
in `build/conda` (presets `debug` and `release` also exist).

## Building on macOS
Install the command line tools of Xcode (`xcode-select --install`), then use `environment-macos.yml`: it has the same libraries as
`environment.yml` but clang 22, required to link the libE57Format of conda-forge.

```bash
git clone https://github.com/micmac-v2/MMVII.git
cd MMVII
conda env create -f environment-macos.yml
conda activate mmvii
cmake -S . -B build -G Ninja
cmake --build build --target full
export PATH="$PWD/bin:$PATH"
```

## Building on Windows
Install **Visual Studio 2022** (or its Build Tools) with the workload *Desktop development with C++* (the conda compiler package
uses it). In a **Miniforge Prompt**:

```bat
git clone https://github.com/micmac-v2/MMVII.git
cd MMVII
conda env create -f environment.yml
conda activate mmvii
cmake -S . -B build
cmake --build build --config Release --target full
```

With **Visual Studio 2026 only** (no 2022 toolset), add `-T v145` to the first `cmake` command. `-G Ninja` selects Ninja instead
(then `cmake --build build --target full`, without `--config`). Run MMVII from the activated environment: it gives the `PATH` to the DLLs.

## Updating the conda environment
When `environment.yml` (or `environment-macos.yml`) has changed, for instance after a `git pull`, **recreate** the environment
instead of updating it: `conda env update` keeps the packages that are no longer listed, and the environment then differs from
the one of the CI. In your checkout, on all systems:

```sh
conda deactivate
conda env remove -n mmvii -y
conda env create -f environment.yml          # macOS: environment-macos.yml
conda activate mmvii
cmake -E rm -rf build                        # the build directory belongs to the old environment
```

Then configure and build again as above, and `cmake --build build --target apib11_install` if you use the Python API
(with Visual Studio, add `--config Release`).

Packages installed by hand (`qt6-main`, `mold`) are lost: install them again. To add a lasting dependency, put it in **both**
environment files, then recreate the environment.

## Building the documentation

In the build directory of any system, the main documentation (`build/Doc/Doc2007_a4.pdf`):

```bash
cmake --build build --target Doc            # add --config Release with Visual Studio
```

The PDF help of the commands is made by every build of `MMVII`. Both use `tectonic` and `pandoc`, from the conda environment.
The HTML documentation of the sources needs doxygen (in `environment.yml`): `doxygen Doxyfile`.

## Building the Python API

The module is built from the build directory, for the Python of the build (give `-DPython_EXECUTABLE=` for another one).
Its tools (Python, pip, pybind11, numpy, doxygen) are in `environment.yml`; in an environment without them, the targets
below install them.

```bash
cmake --build build --target apib11           # module in apib11/: PYTHONPATH=<checkout>/apib11
cmake --build build --target apib11_install   # + local wheel installed with pip
cmake --build build --target apib11_wheel     # Linux: standalone wheel in build/apib11/dist/
```

See [apib11/README.md](apib11/README.md) for the kinds of wheels.

## Building in a container image

For Linux, the image described by the [Dockerfile](Dockerfile) holds the whole toolchain (the conda environment of
`environment.yml` and `environment-linux-tools.yml`) and no MMVII: it compiles the sources you give it, so nothing but Docker has
to be installed. Make it from your checkout:

```sh
mkdir -p /tmp/mmvii-context
cp environment.yml environment-linux-tools.yml /tmp/mmvii-context/
docker build -t build-mmvii -f Dockerfile /tmp/mmvii-context
```

(The CI also publishes it, as `ghcr.io/micmac-v2/build-mmvii`.) Then, in your source directory:

```sh
docker run --rm -v "$PWD:$PWD" -w "$PWD" build-mmvii mmvii-build                     # full build
docker run --rm -v "$PWD:$PWD" -w "$PWD" build-mmvii cmake --build build --target Doc
docker run --rm -it -v "$PWD:$PWD" -w "$PWD" build-mmvii                             # a shell
```

The container runs as the owner of the directory given by `-w`, so the files it writes (`bin/`, `build/`,
`src/GeneratedCodes/`) belong to you. A build directory configured in the container is only usable in the container.
With Singularity/Apptainer, use `run` rather than `exec`, so that the environment of the image is set.

## Build options

- `-DCMAKE_BUILD_TYPE=`: `RelWithDebInfo` (default, `-O3 -g`, assertions kept), `Release`, `Debug`.
- `-DvMMVII_BUILD=ON`: the graphical front end **vMMVII**, which helps writing commands (beta, no documentation). It needs Qt:
  `conda install qt6-main`.
- `-DMMVII_KEEP_LIBRARY_MMV1=ON -DMMV1_PATH=<MicMac v1 sources>`: MMVII does not use **[MicMac v1](https://github.com/micmacIGN/micmac)**
  any more, but a few features not yet rewritten need its library; they are disabled otherwise.
- Targets `clean`, `distclean` (also removes the generated code).

# License
This project is licensed under the **CECILL-B** License - see the **[LICENSE.md](LICENSE.md)** file for details.

The MMVII sources include code of other authors, each under its own license:

 - **SIFT** (`src/TiePointExtraction/sift*`): Copyright (c) 2006 The Regents of the University of California, written by Andrea
   Vedaldi. Use, copy, modification and distribution are granted **for educational, research and non-profit purposes only** (full
   notice at the top of the files). CeCILL-B does not have this restriction: it applies to this code, and so to the MMVII binaries,
   that contain it.
 - ANN (`src/TiePointExtraction/`): Copyright (c) 1997-2005 University of Maryland, Sunil Arya and David Mount, LGPL,
   https://www.cs.umd.edu/~mount/ANN/
 - Eigen: Copyright (C) 2008 Gael Guennebaud and others, Mozilla Public License 2.0 (some parts under BSD or LGPL),
   https://eigen.tuxfamily.org
 - MarketIO (`src/TestLibsExtern/MarketIO.h`, from Eigen): Copyright (C) 2011 Gael Guennebaud, LGPL 3 or later, or GPL 2 or later
 - hapPLY: Copyright (c) 2018 Nick Sharp, MIT license, https://github.com/nmwsharp/happly
 - Delaunay/delaunator: Copyright (c) 2018 Volodymyr Bilonenko, MIT license
 - Liberation Mono font (images in `MMVII-RessourceDir/Fonts/`): SIL Open Font License 1.1, license in that directory

The binary archives, the container image and the wheels also carry libraries from conda-forge, under their own licenses. Their
`licenses/` directory holds the texts, versions and sources of these libraries and, in `licenses/MMVII/`, the notices of the code
listed above.


# Useful links
* [MicMac v1](https://github.com/micmacIGN/micmac)
* [MMVII Documentation](https://github.com/micmac-V2/MMVII/releases/tag/MMVII_Documentation)
* [MMVII Programming Session 22-24 Nov 2023](https://www.youtube.com/playlist?list=PLO_lg_3H3aFuMamUsImMzNGPwfkAZge5m)
