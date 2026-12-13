#!/bin/sh
# Fail the wheel build early if the container's GCC is too old.
# manylinux_2_28 images ship a gcc-toolset with a current GCC; older
# manylinux2014 images do not, and NumPy cannot be built with them.
set -e
gcc --version | head -n 1
major=$(gcc -dumpversion | cut -d. -f1)
if [ "$major" -lt 10 ]; then
  echo "error: GCC >= 10 required for the wheel build, found $(gcc -dumpversion)" >&2
  exit 1
fi
