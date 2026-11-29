from setuptools import setup

try:
    from pybind11.setup_helpers import Pybind11Extension, build_ext
except ImportError:  # pure-Python install
    ext_modules, cmdclass = [], {}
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
    cmdclass = {"build_ext": build_ext}

setup(ext_modules=ext_modules, cmdclass=cmdclass)
