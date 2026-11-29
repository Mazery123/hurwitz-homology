import os
import shutil
import subprocess
import sys

from setuptools import setup

NATIVE_BINARIES = ["hurwitz-fp31", "hurwitz-fp"]
HERE = os.path.dirname(os.path.abspath(__file__))

try:
    from pybind11.setup_helpers import Pybind11Extension, build_ext
except ImportError:  # pure-Python install
    from setuptools.command.build_ext import build_ext
    ext_modules = []
else:
    ext_modules = [
        Pybind11Extension(
            "hurwitz_homology._core",
            ["src/core.cpp"],
            cxx_std=17,
            extra_compile_args=["-O3"],
        )
    ]
    for ext in ext_modules:
        ext.optional = True  # fall back to the Python solver if compilation fails


class build_native(build_ext):
    """Also build the optimized native solver (needs make, a C++17 compiler and GMP)."""

    def run(self):
        super().run()
        native = os.path.join(HERE, "native")
        targets = [f"build/{b}" for b in NATIVE_BINARIES]
        jobs = str(os.cpu_count() or 2)
        try:
            subprocess.run(["make", "-C", native, "-j", jobs, *targets], check=True)
        except (OSError, subprocess.CalledProcessError) as exc:
            print(f"warning: native solver not built ({exc}); install libgmp-dev and make. "
                  "Falling back to the cpp/python backends.", file=sys.stderr)
            return
        dests = [os.path.join(HERE, "hurwitz_homology", "bin"),
                 os.path.join(self.build_lib, "hurwitz_homology", "bin")]
        for dest in dests:
            os.makedirs(dest, exist_ok=True)
            for b in NATIVE_BINARIES:
                shutil.copy2(os.path.join(native, "build", b), dest)


setup(ext_modules=ext_modules, cmdclass={"build_ext": build_native},
      package_data={"hurwitz_homology": ["bin/*"]})
