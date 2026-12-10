MicMac v2 Python3 API
=====================


Dependencies
------------

Python (>= 3.7) and doxygen (generates the documentation of the module), see "Python API (apib11)" in the main README.md:

    conda install python pip doxygen      (in the mmvii environment)

pybind11 and numpy are installed by pip itself when building the wheel.


Compilation
-----------

First, compile MMv2 and its library, with the dependency provider (MMVII_DEPS) you will use here:

    cmake --build build --target P2007 MMVII

Then, in 'apib11' directory and the conda environment:

    pip wheel . --no-deps -w dist/

With MMVII_DEPS=system, give it to CMake:

    CMAKE_ARGS="-DMMVII_DEPS=system" pip wheel . --no-deps -w dist/


Installation
------------

    pip install --force-reinstall dist/mmvii*.whl


Distribution
------------

The file dist/MMVII-*.whl, created at compilation, can be distributed to machines with same OS, architecture and python version.

This file contains all the necessary files to run the module:
MMVII does not have to be installed on the machine to use the python module.
Not yet true: the module loads shared libraries (PDAL, and with conda all of them) from the build machine, so the wheel only runs where it was built.

It can be installed with:

    pip3 install MMVII-*.whl

Upgrade pip if needed:

    python3 -m pip install --upgrade pip


Usage
-----

```python
    import MMVII
```

The built-in Python help system can be used to have information about the API.

See 'examples' directory for use cases.


Binding Conventions
-------------------
  - implement python binding in a .cpp files that matches th C++ header.<p> (i.e. a binding for a C++ class that is declared in MMVII_MyClass.h we'll be implemented in py_MMVII_MyClass.cpp)
  - class names are the same as in C++ but without the leading 'c'
  - functions, methods, properties are the same as in C++ but with initial letter in lower case (and 'm' removed from class variables names)

