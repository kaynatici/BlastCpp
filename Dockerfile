# Multi-stage Dockerfile for blastcpp
# Supports optional local BLAST+ installation via --build-arg INSTALL_BLAST=1
# Non-root user execution and HTTPS/OpenSSL support for NCBI remote backend

# Stage 1: Build stage
FROM gcc:13-bookworm AS builder

ARG DEBIAN_FRONTEND=noninteractive
RUN echo 'Acquire::Check-Valid-Until "false"; Acquire::Check-Date "false";' > /etc/apt/apt.conf.d/99no-check-date && \
    apt-get update && apt-get install -y --no-install-recommends \
    cmake \
    ninja-build \
    git \
    ca-certificates \
    libssl-dev \
    zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app

# Copy CMake configuration and source code
COPY CMakeLists.txt ./
COPY include/ ./include/
COPY src/ ./src/
COPY tests/ ./tests/
COPY web/ ./web/

# Configure and compile in Release mode
RUN cmake -B build -G Ninja \
    -DCMAKE_BUILD_TYPE=Release \
    -DBUILD_TESTING=ON \
    && cmake --build build --target blastcpp blastcpp_server blastcpp_tests

# Run unit tests during build
RUN ctest --test-dir build --output-on-failure

# Stage 2: Minimal Runtime stage
FROM debian:bookworm-slim AS runtime

ARG INSTALL_BLAST=0
ARG DEBIAN_FRONTEND=noninteractive

RUN echo 'Acquire::Check-Valid-Until "false"; Acquire::Check-Date "false";' > /etc/apt/apt.conf.d/99no-check-date && \
    apt-get update && apt-get install -y --no-install-recommends \
    libstdc++6 \
    libbrotli1 \
    zlib1g \
    libssl3 \
    ca-certificates \
    curl \
    && if [ "$INSTALL_BLAST" = "1" ]; then \
        apt-get install -y --no-install-recommends ncbi-blast+; \
    fi \
    && rm -rf /var/lib/apt/lists/*

# Create unprivileged service user and group
RUN groupadd -r -g 1001 blastcpp && \
    useradd -r -u 1001 -g blastcpp -s /sbin/nologin -d /blastcpp blastcpp

WORKDIR /blastcpp

# Copy compiled binaries from builder stage
COPY --from=builder /app/build/blastcpp /usr/local/bin/blastcpp
COPY --from=builder /app/build/blastcpp_server /usr/local/bin/blastcpp_server

# Copy static web assets
COPY web/ ./web/

# Create runtime directories with appropriate ownership
RUN mkdir -p /blastcpp/data /blastcpp/logs && \
    chown -R blastcpp:blastcpp /blastcpp

# Drop privileges to non-root user
USER blastcpp:blastcpp

# Default port for Web UI & REST API
EXPOSE 8080

# Healthcheck testing server readiness
HEALTHCHECK --interval=15s --timeout=5s --start-period=5s --retries=3 \
  CMD curl -f http://localhost:8080/api/backends || exit 1

# Default command: launch web server serving /blastcpp/web and looking for indices in /blastcpp/data
ENTRYPOINT ["blastcpp_server"]
CMD ["--data-dir", "/blastcpp/data", "--port", "8080", "--host", "0.0.0.0", "--web-dir", "/blastcpp/web", "--config", "/blastcpp/config.json"]
