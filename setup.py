"""Builds the native solver (``native/``, needs make, a C++17 compiler and GMP)."""

import os
import shutil
import subprocess

from setuptools import Distribution, setup
from setuptools.command.build_ext import build_ext

NATIVE_BINARIES = ["hurwitz-fp31", "hurwitz-fp", "hurwitz-q"]
HERE = os.path.dirname(os.path.abspath(__file__))


class build_native(build_ext):
    def run(self):
        native = os.path.join(HERE, "native")
        targets = [f"build/{b}" for b in NATIVE_BINARIES]
        subprocess.run(["make", "-C", native, "-j", str(os.cpu_count() or 2), *targets], check=True)
        for dest in (os.path.join(HERE, "hurwitz_homology", "bin"),
                     os.path.join(self.build_lib, "hurwitz_homology", "bin")):
            os.makedirs(dest, exist_ok=True)
            for b in NATIVE_BINARIES:
                shutil.copy2(os.path.join(native, "build", b), dest)


class BinaryDistribution(Distribution):
    def has_ext_modules(self):
        return True


setup(cmdclass={"build_ext": build_native}, distclass=BinaryDistribution,
      package_data={"hurwitz_homology": ["bin/*"]})
