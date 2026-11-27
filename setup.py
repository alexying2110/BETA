from setuptools import Extension, setup

setup(ext_modules=[Extension(
    "beta._misp",
    sources=["src/beta/misp/_mispmodule.c", "src/beta/misp/misp_core.c"],
    include_dirs=["src/beta/misp"],
    extra_compile_args=["-O3", "-std=c99", "-ffp-contract=off"],
)])
