"""Builds fuzz_backproject from two villa trees: fuzz_backproject.py OLD NEW FUZZ.cpp OUTDIR
The old code gets its own namespace, so that both fit in one program."""
import re, subprocess, sys
from pathlib import Path
old, new, fuzz, out = map(Path, sys.argv[1:]); part = 'foundation/vc_tomography'; out.mkdir(parents=True, exist_ok=True)
for name in ('src/cpu/backproject.cpp', 'src/common/interp_core.hpp', 'src/common/hd_math.hpp', 'include/vc_tomography/kernels.hpp', 'include/vc_tomography/common.hpp'):
    text = re.sub(r'\bvc_tomography\b(?!/)', 'vc_tomography_old', (old / part / name).read_text())
    (out / 'old' / name).parent.mkdir(parents=True, exist_ok=True); (out / 'old' / name).write_text(text)
cxx = ['g++', '-std=c++20', '-fopenmp', '-march=native']
for tree, obj in ((out / 'old', 'old.o'), (new / part, 'new.o')):   # the flags of villa's CMakeLists.txt
    subprocess.run([*cxx, '-O3', '-ffp-contract=off', f'-I{tree}/src', f'-I{tree}/include', '-c', f'{tree}/src/cpu/backproject.cpp', '-o', str(out / obj)], check=True)
subprocess.run([*cxx, '-O2', f'-I{new}/{part}/include', str(fuzz), str(out / 'old.o'), str(out / 'new.o'), '-o', str(out / 'fuzz')], check=True)
