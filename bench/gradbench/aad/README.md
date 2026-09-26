# aad

[aad](https://github.com/greandrew/tad) is a tapeless adjoint AD library for C++20 and CUDA. There is
no tape: every adjoint is a hand-written (here: agent-written and agent-reviewed) function made of a
forward sweep followed by a mirrored reverse sweep, built from an expression-template number type
`aad::ad<T>` whose assignment `adj(y) = e` propagates `y`'s adjoint into the leaves of `e`.

This directory is generated. Its source of truth is `bench/gradbench/aad/` in the aad repository,
and `bench/gradbench/sync.sh` copies it, together with the library headers, into
`third_party/gradbench/tools/aad/`.

Outside Docker, from the GradBench root:

```sh
make -C cpp
./gradbench run --eval "./gradbench repo eval hello" --tool "python3 python/gradbench/gradbench/cpp.py aad"
```
