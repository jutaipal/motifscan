# Builds src/tss_lib.c into tss_motif/_core (a plain shared library loaded with ctypes).
# Flags as in the CLI compile line; -ffast-math must NOT be added (changes hits exactly at the cutoff).
# -march=native only on x86-64: Apple clang on Apple Silicon (arm64) may reject it.
import platform
from setuptools import setup, Extension

cflags = ["-O3", "-pthread"]
if platform.machine().lower() in ("x86_64", "amd64"):
    cflags.append("-march=native")

setup(ext_modules=[Extension(
    "tss_motif._core",
    sources=["src/tss_lib.c"],
    depends=["src/tss_motif_heatmap_v2.c", "src/seqio.c", "src/seeds.c", "src/extend.c", "src/motif.c", "src/bgmatch.c", "src/bestmatch.c", "src/keepfeat.c", "src/orient.c"],
    extra_compile_args=cflags,
    extra_link_args=["-pthread"],
    libraries=["m", "z"],
)])
