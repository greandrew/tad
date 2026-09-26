FROM debian:trixie
WORKDIR /gradbench

# Build dependencies: aad needs C++20 and GCC 13+ (trixie ships GCC 14).
RUN apt-get update && apt-get install -y build-essential python3 wget

# Download C++ dependencies.
COPY cpp cpp
RUN make -C cpp

# `COPY` the rest of the files.
COPY python python
COPY tools/aad tools/aad

ENTRYPOINT ["python3", "python/gradbench/gradbench/cpp.py", "aad"]
LABEL org.opencontainers.image.source=https://github.com/gradbench/gradbench
