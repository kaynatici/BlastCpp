# Multi-stage Dockerfile for blastcpp

# Stage 1: Build stage
FROM gcc:13-bookworm AS builder

RUN echo 'Acquire::Check-Valid-Until "false"; Acquire::Check-Date "false";' > /etc/apt/apt.conf.d/99no-check-date && \
    apt-get update && apt-get install -y --no-install-recommends \
    cmake \
    ninja-build \
    git \
    ca-certificates \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app

# Copy CMake configuration and source code
COPY CMakeLists.txt ./
COPY include/ ./include/
COPY src/ ./src/
COPY tests/ ./tests/
COPY web/ ./web/

# Configure and compile in Release mode with statically linked libstdc++ for portability
RUN cmake -B build -G Ninja \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_EXE_LINKER_FLAGS="-static-libstdc++ -static-libgcc" \
    -DBUILD_TESTING=ON \
    && cmake --build build --target blastcpp blastcpp_server blastcpp_tests

# Run unit tests during build
RUN ctest --test-dir build --output-on-failure

# Stage 2: Minimal Runtime stage
FROM debian:bookworm-slim AS runtime

RUN echo 'Acquire::Check-Valid-Until "false"; Acquire::Check-Date "false";' > /etc/apt/apt.conf.d/99no-check-date && \
    apt-get update && apt-get install -y --no-install-recommends \
    libstdc++6 \
    libbrotli1 \
    zlib1g \
    ca-certificates \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /blastcpp

# Copy compiled binaries from builder stage
COPY --from=builder /app/build/blastcpp /usr/local/bin/blastcpp
COPY --from=builder /app/build/blastcpp_server /usr/local/bin/blastcpp_server

# Copy static web assets
COPY web/ ./web/

# Create data directory for database indices
RUN mkdir -p /blastcpp/data

# Default port for Web UI & REST API
EXPOSE 8080

# Healthcheck
HEALTHCHECK --interval=10s --timeout=3s --start-period=5s --retries=3 \
  CMD test -f /usr/local/bin/blastcpp_server || exit 1

# Default command: launch web server serving /blastcpp/web and looking for indices in /blastcpp/data
ENTRYPOINT ["blastcpp_server"]
CMD ["--data-dir", "/blastcpp/data", "--port", "8080", "--host", "0.0.0.0", "--web-dir", "/blastcpp/web"]
