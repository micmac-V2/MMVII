import os
import sys
from pathlib import Path

mmv2_src_relative_path = '../'

mm_data_path = None

def has_bin(d):
    return os.path.isfile(d + '/bin/MMVII') or os.path.isfile(d + '/bin/MMVII.exe')

here = os.path.dirname(os.path.abspath(__file__))

# standalone wheel (ninja apib11_wheel): bin/, MMVII-RessourceDir/, MMVII-LocalParameters/ are in mmvii_data/ beside this file
if has_bin(here + '/mmvii_data'):
    mm_data_path = here + '/mmvii_data'
    # PROJ and GDAL data, GDAL plugins (JPEG2000) bundled by the portable wheel (the conda environment gives them otherwise)
    for var, sub in (('PROJ_DATA', 'share/proj'), ('GDAL_DATA', 'share/gdal'), ('GDAL_DRIVER_PATH', 'lib/gdalplugins')):
        if os.path.isdir(mm_data_path + '/' + sub):
            os.environ.setdefault(var, mm_data_path + '/' + sub)
    # Windows: delvewheel puts the DLLs beside this file, the GDAL plugins and bin/MMVII.exe find them through PATH
    if sys.platform == 'win32':
        os.environ['PATH'] = here + os.pathsep + os.environ.get('PATH', '')

# local wheel (ninja apib11_install): _MMVII_root.py gives the MMVII checkout it was built from
if mm_data_path is None:
    try:
        from _MMVII_root import root as local_root
        if has_bin(local_root):
            mm_data_path = local_root
        else:
            print('Warning: the MMVII checkout of this local installation is gone:', local_root)
    except ImportError:
        pass

# test if run from MMVII sources
if mm_data_path is None:
    test_path = os.path.normpath(os.path.dirname(__file__) + '/' + mmv2_src_relative_path)
    if os.path.isfile(test_path + '/bin/MMVII'):
        print("Using local MMVII")
        mm_data_path = test_path
        #search for .so file
        so_path = None
        for path in Path('build').rglob('_MMVII.*.so'):
            if so_path is None:
                so_path = path.parent
            else :
                print('Warning: multiple _MMVII.*.so files found in build directory')
        if so_path is not None:
            print("Using _MMVII.*.so file from directory ",so_path)
            sys.path = [ str(so_path) ] + sys.path

if mm_data_path is not None:
    print('MMVII path:', mm_data_path)
    from _MMVII import *
    themodule = MM_Module(mm_data_path)
else:
    print('Error: impossible to find MMVII binary. Error at installation?')
