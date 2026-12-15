# Build context is the repository root (see compose.yml), so the solver is
# compiled from source with the same preset used for local MPI builds.

# Build stage: MPI toolchain, HDF5 and the solver sources.
FROM ubuntu:26.04 AS build

ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update && apt-get install -y --no-install-recommends \
    ca-certificates \
    curl \
    gcc \
    g++ \
    gfortran \
    cmake \
    ninja-build \
    libopenmpi-dev \
    && rm -rf /var/lib/apt/lists/*

# Ubuntu does not package HDF5 2.x. Build it before copying the sources so the
# layer is reused while the solver changes.
COPY scripts/build-hdf5.sh /usr/local/bin/build-hdf5.sh
RUN build-hdf5.sh parallel /opt/hdf5

WORKDIR /src
COPY . .

# The build reads the commit from git_info.txt when .git is not in the context.
# HDF5 is linked statically, so the runtime image does not need it.
ARG GIT_COMMIT=UNKNOWN
RUN echo "GIT_COMMIT=\"${GIT_COMMIT}\"" > git_info.txt \
    && cmake --fresh --preset rls-mpi -DSEMBA_FDTD_ENABLE_TEST=OFF \
        -DHDF5_ROOT=/opt/hdf5 -DHDF5_USE_STATIC_LIBRARIES=TRUE \
    && cmake --build --preset rls-mpi --target semba-fdtd

# Runtime stage: only the libraries the solver links against, plus the MPI and SSH tools.
FROM ubuntu:26.04

ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update && apt-get install -y --no-install-recommends \
    openssh-server \
    openmpi-bin \
    libgfortran5 \
    procps \
    iputils-ping \
    && rm -rf /var/lib/apt/lists/*

# Unprivileged user that runs mpirun and the solver. Ubuntu already ships uid 1000
# as "ubuntu"; rename it so the uid matches the owner of the host work/ directory.
RUN usermod -l mpi -d /home/mpi -m ubuntu \
    && mkdir -p /run/sshd

COPY --from=build /src/build-rls-mpi/bin/semba-fdtd /usr/local/bin/semba-fdtd
COPY docker/cluster/entrypoint.sh /usr/local/bin/entrypoint.sh
RUN chmod 0755 /usr/local/bin/entrypoint.sh

ENTRYPOINT ["/usr/local/bin/entrypoint.sh"]
