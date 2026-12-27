MicMac v2 Python3 API
=====================


Dependencies
------------

Python, pybind11, numpy and doxygen (generates the documentation of the module), patchelf on Linux. They are in
`environment.yml`; in an environment without them, the targets below install them (`ninja apib11_deps` does only that).


Compilation, installation
-------------------------

In the build directory of MMVII (`make` instead of `ninja` works too), from the environment of the Python you want
(the module is built for one version of Python; `-DPython_EXECUTABLE=` to choose another):

    ninja apib11            the module _MMVII*.so in this directory;
                            to use it from the sources: PYTHONPATH=<this directory> python -c "import MMVII"
    ninja apib11_install    + a local wheel (module + path of this checkout), installed with pip in the Python of the build,
                            or in -DAPIB11_INSTALL_PYTHON=<python of a venv of the same version>
    ninja apib11_wheel      a standalone wheel in <builddir>/apib11/dist (see below)
    ninja apib11_wheel_portable   wheel in <builddir>/apib11/portable whose libraries are bundled afterwards by auditwheel
                            (Linux), delocate (macOS) or delvewheel (Windows): any Python, no conda (made by the CI)

The local wheel works on this machine only, as long as the checkout and the conda environment of the build exist.
Uninstall: `pip uninstall MMVII`.


Standalone wheel
----------------

`<builddir>/apib11/dist/mmvii-*.whl` contains the module, a stripped `MMVII` binary and its resources (`mmvii_data/`):
it is installed without the checkout. Linux and conda only for now. The shared libraries (GDAL, PROJ, PDAL...) are not in the wheel:
the module finds those of the conda environment where it is installed (relative rpath). `dist/mmvii-runtime.txt` lists the conda
packages (as they are in the build environment) that this environment needs:

    conda create -n my_env --file mmvii-runtime.txt pip
    conda activate my_env
    pip install mmvii-*.whl

The wheel of the pip/PyPI world (any Python, libraries bundled) is made by the CI (`.github/workflows/conda_build.yml`, one wheel
per Python 3.10-3.15 and per OS, tested in a clean runner without conda, published in the releases <OS>_MMVII_APIPY: see the
main README.md).


Usage
-----

```python
    import MMVII
```

The built-in Python help system can be used to have information about the API.

See 'examples' directory for use cases. `python examples/ex_minimal.py` checks an installed module (wheel of a release or
`ninja apib11_install`): it needs only the module and numpy, no MMVII sources.


Binding Conventions
-------------------
  - implement python binding in a .cpp files that matches th C++ header.<p> (i.e. a binding for a C++ class that is declared in MMVII_MyClass.h we'll be implemented in py_MMVII_MyClass.cpp)
  - class names are the same as in C++ but without the leading 'c'
  - functions, methods, properties are the same as in C++ but with initial letter in lower case (and 'm' removed from class variables names)

