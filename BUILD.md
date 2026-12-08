# Building the two executables

Folders
- src/       SWAT+ rev. 61.0.2 source with the PF-module files and the shared bug fixes
- patched/   PF versions of the files that differ between the two executables
- CMakeLists.txt builds both targets from this tree:
  - swatplus_default : src/ without permafrost_*.f90 and pf_*.f90
  - swatplus_pf      : src/ with patched/ replacing the matching files, PERMAFROST defined

Windows (MinGW gfortran, e.g. Strawberry Perl), from this folder:

    cmake -S . -B build -G "MinGW Makefiles" -DCMAKE_BUILD_TYPE=Release
    cmake --build build --target swatplus_pf swatplus_default

Linux:

    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
    cmake --build build --target swatplus_pf swatplus_default -j

Use Release for production runs. Debug builds add -fcheck=all and floating-point
traps to both executables, which stop on harmless underflows.
