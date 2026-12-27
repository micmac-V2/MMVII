"""
    Minimal test of an installed MMVII module (wheel of the releases, or "ninja apib11_install").
    Needs only the module and numpy: no MMVII sources, no data files.
    Usage: python ex_minimal.py        (prints "MMVII OK", else stops with an error)
"""
import base64
import math
import os
import subprocess
import tempfile

import numpy as np
import MMVII

# lossless 8x8 JPEG2000 image, pixel(x,y) = 3*(x+8*y)
JP2 = """
AAAADGpQICANCocKAAAAFGZ0eXBqcDIgAAAAAGpwMiAAAAAtanAyaAAAABZpaGRyAAAACAAAAAgA
AQcHAAAAAAAPY29scgEAAAAAABEAAADTanAyY/9P/1EAKQACAAAACAAAAAgAAAAAAAAAAAAAAAgA
AAAIAAAAAAAAAAAAAQcBAf9SAA0BAAABAAAEBAABmf9cAARAQP9kAD0AAUNyZWF0ZWQgYnkgT3Bl
bkpQRUcgdmVyc2lvbiAyLjUuMC4gTE9TU0xFU1Mgc2V0dGluZ3MgdXNlZP+QAAoAAAAAAEgAAf+T
34G4EisFFLlzPrIKsnnCbvFwP9F/4cbSi8CJElKlBOpbCx6sbkdudkkvc64TrfGlJpIBfl5eXlsQ
DP/Z
"""


def check(ok, what):
    if not ok:
        raise SystemExit("MMVII test FAILED: " + what)
    print("  ok:", what)


print("module:", MMVII.__file__)

# geometry: a quarter turn around Z, and its inverse
rot = MMVII.Rotation3D.rotFromAxe((0, 0, 1), math.pi / 2)
p = np.array(rot.value((1, 2, 3)))
check(np.allclose(p, (-2, 1, 3)), "rotation of a point")
check(np.allclose(rot.inverse(p), (1, 2, 3)), "inverse rotation")

# image files are read by GDAL: PNM, and JPEG2000 which needs a separate GDAL driver
expected = np.array([[3 * (x + 8 * y) for x in range(8)] for y in range(8)], dtype=np.uint8)
with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
    for name, content in (("test.pnm", b"P5\n8 8\n255\n" + expected.tobytes()),
                          ("test.jp2", base64.b64decode(JP2))):
        path = os.path.join(tmp, name).replace(os.sep, "/")
        with open(path, "wb") as f:
            f.write(content)
        im = MMVII.Im2Duc.fromFile(path)
        check(np.array_equal(np.array(im, copy=False), expected), "read " + name)
    # the binary shipped with the module starts and reads the JPEG2000 image too (run in tmp: it writes a log there)
    binary = MMVII.mm_data_path + "/bin/MMVII" + (".exe" if os.name == "nt" else "")
    code = subprocess.run([binary, "ImageMetadata", "test.jp2"], cwd=tmp).returncode
    check(code == 0, "bin/MMVII reads test.jp2 (exit code %s)" % hex(code))

print("MMVII OK")
