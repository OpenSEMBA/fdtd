#!/usr/bin/env bash
# Build and install HDF5 with Fortran support from the official source release.
#
# Usage: scripts/build-hdf5.sh <serial|parallel> <install-prefix> [work-dir]
#
#   serial    HDF5 without MPI. Compilers default to $CC and $FC, or to gcc and
#             gfortran when those are not set.
#   parallel  HDF5 with MPI. Compilers default to the mpicc and mpifort
#             wrappers, whatever CC and FC are. Select the compilers behind
#             the wrappers with OMPI_CC and OMPI_FC (Open MPI) or the
#             equivalent variables of your MPI.
#
# HDF5_CC and HDF5_FC override the compilers of either flavour.
# HDF5_BUILD_TOOLS=ON also builds h5dump, h5ls and the other command line
# tools. The build is skipped when the prefix already holds the same version
# and flavour. The work directory defaults to a temporary directory that is
# removed on exit.
#
# Select the result when configuring the solver with -DHDF5_ROOT=<install-prefix>.

set -euo pipefail

HDF5_VERSION="2.3.0"
HDF5_SHA256="cd462ef0578927ae75f9e010a806b0dd28f19152db2abf6919cb94f9d5b9b8b0"
HDF5_URL="https://github.com/HDFGroup/hdf5/releases/download/${HDF5_VERSION}/hdf5-${HDF5_VERSION}.tar.gz"

usage() {
    sed -n '2,/^$/p' "$0" | sed 's/^# \{0,1\}//'
    exit 2
}

[ $# -ge 2 ] && [ $# -le 3 ] || usage

flavour="$1"
prefix="$2"
case "${flavour}" in
    serial)
        parallel=OFF
        compiler_c="${HDF5_CC:-${CC:-gcc}}"
        compiler_fortran="${HDF5_FC:-${FC:-gfortran}}"
        ;;
    parallel)
        parallel=ON
        compiler_c="${HDF5_CC:-mpicc}"
        compiler_fortran="${HDF5_FC:-mpifort}"
        ;;
    *) usage ;;
esac

settings="$(find "${prefix}" -name libhdf5.settings 2>/dev/null | head -n 1 || true)"
if [ -n "${settings}" ] \
    && grep -q "HDF5 Version: *${HDF5_VERSION}\$" "${settings}" \
    && grep -q "Parallel HDF5: *${parallel}\$" "${settings}"; then
    echo "HDF5 ${HDF5_VERSION} (${flavour}) is already installed in ${prefix}"
    exit 0
fi

if [ $# -eq 3 ]; then
    work="$3"
    mkdir -p "${work}"
else
    work="$(mktemp -d)"
    trap 'rm -rf "${work}"' EXIT
fi

echo "=== Downloading HDF5 ${HDF5_VERSION} ==="
archive="${work}/hdf5-${HDF5_VERSION}.tar.gz"
if [ ! -f "${archive}" ]; then
    curl --fail --silent --show-error --location --output "${archive}" "${HDF5_URL}"
fi
echo "${HDF5_SHA256}  ${archive}" | sha256sum --check --quiet -
tar -xzf "${archive}" -C "${work}"

echo "=== Building HDF5 ${HDF5_VERSION} (${flavour}) ==="
jobs="$(nproc 2>/dev/null || echo 2)"
generator=()
if command -v ninja >/dev/null 2>&1; then
    generator=(-G Ninja)
fi
CC="${compiler_c}" FC="${compiler_fortran}" cmake \
    ${generator[@]+"${generator[@]}"} \
    -S "${work}/hdf5-${HDF5_VERSION}" \
    -B "${work}/build-${flavour}" \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX="${prefix}" \
    -DHDF5_BUILD_FORTRAN=ON \
    -DHDF5_BUILD_HL_LIB=ON \
    -DHDF5_ENABLE_PARALLEL="${parallel}" \
    -DHDF5_ENABLE_Z_LIB_SUPPORT=NO \
    -DHDF5_BUILD_TOOLS="${HDF5_BUILD_TOOLS:-OFF}" \
    -DHDF5_BUILD_CPP_LIB=OFF \
    -DHDF5_BUILD_JAVA=OFF \
    -DHDF5_BUILD_EXAMPLES=OFF \
    -DBUILD_TESTING=OFF
cmake --build "${work}/build-${flavour}" -j "${jobs}"
cmake --install "${work}/build-${flavour}"

echo "=== HDF5 ${HDF5_VERSION} (${flavour}) installed in ${prefix} ==="
