"""Build the optional extension in this source release for the current CPython."""

import os
import sys
from pathlib import Path


def main():
    if sys.implementation.name != "cpython":
        sys.exit("The optional native extension requires CPython.")
    if sys.platform == "win32":
        compile_args = ["/O2", "/std:c11", "/fp:strict"]
        libraries = []
    elif sys.platform.startswith("linux"):
        compile_args = [
            "-O3", "-std=c99", "-fno-fast-math", "-ffp-contract=off",
            "-fexcess-precision=standard",
        ]
        libraries = ["m"]
    else:
        sys.exit("This build script supports Linux with GCC and Windows with MSVC.")

    try:
        from setuptools import Extension, setup
    except ModuleNotFoundError as exc:
        if exc.name != "setuptools":
            raise
        sys.exit("Building requires setuptools. Run: python -m pip install setuptools")

    os.chdir(Path(__file__).resolve().parents[1])
    extension = Extension(
        "tigrarraysearcher._native",
        sources=["tigrarraysearcher/_native.c"],
        libraries=libraries,
        extra_compile_args=compile_args,
    )
    # Force a compile even if the archive contains a binary for this ABI.
    setup(
        name="tigr-array-searcher",
        packages=["tigrarraysearcher"],
        ext_modules=[extension],
        script_args=["build_ext", "--inplace", "--force"],
    )


if __name__ == "__main__":
    main()
