# PIZ — Integrated Physics Simulation Engine

PIZ is a Windows-first, extensible physics simulation workbench. The project is being built around a deterministic CPU reference solver, optional GPU acceleration, independently testable physics modules, and a lightweight desktop GUI.

## Primary hardware target

The minimum performance and compatibility target is:

- CPU: 5th-generation Intel Core i3 (Broadwell-class; prioritize low-power dual-core configurations)
- GPU: NVIDIA GeForce GTX 1050 with 2 GB VRAM
- OS: Windows x64

The engine must remain usable on CPU alone. GPU acceleration is optional and must never be required to open a project or run a simulation.

## Current foundation

- C++20 and CMake
- Deterministic fixed-step simulation clock
- 2D vector and particle primitives
- Semi-implicit Euler integration and uniform gravity
- Native Win32 desktop application shell
- CTest-based unit tests
- GitHub Actions on a Windows self-hosted runner

## Performance design rules

- Keep the CPU solver as the correctness/reference implementation.
- Use a small worker pool and avoid oversubscribing a 2-core / 4-thread class CPU.
- Add runtime-dispatched SIMD paths (baseline-safe scalar path first; AVX2/FMA only after runtime feature detection).
- Prefer data-oriented, cache-friendly particle and solver storage.
- Keep GPU work asynchronous where practical and batch transfers; do not upload/download full simulation state every frame.
- Treat 2 GB VRAM as a strict constraint. Query available dedicated memory at runtime, reserve headroom for Windows/display use, and enforce a configurable engine budget.
- Automatically fall back to CPU when the GPU backend is unavailable, out of memory, or slower for a given workload.
- Keep the GUI and renderer lightweight; prioritize stable frame pacing over expensive visual effects.

## GPU direction

The first Windows GPU path will be evaluated around Direct3D 11 compute shaders (DirectCompute), which avoids making CUDA a mandatory installation dependency. The backend must detect adapter capabilities and memory availability at runtime. The CPU path remains fully functional on systems without a supported GPU.

Actual GTX 1050 performance and GPU correctness must be measured on physical hardware; a generic GitHub runner build does not count as GPU validation.

## Build (Visual Studio 2022)

```powershell
cmake -S . -B build -A x64 -DPIZ_BUILD_TESTS=ON
cmake --build build --config Release --parallel
ctest --test-dir build -C Release --output-on-failure
```

## Windows runner

The workflow targets a self-hosted Windows x64 runner with CMake and Visual Studio 2022 C++ build tools installed. Add the labels `self-hosted`, `Windows`, and `X64` to that runner.

## Architecture direction

The engine will grow through isolated modules for particles, rigid bodies, collision detection/response, fluids, waves, gravity, and electromagnetism. CPU and GPU execution backends will be separated from physics models so each model can be tested against the CPU reference. The GUI will expose experiment setup, solver settings, live 2D/3D visualization, plots, and measurement/export tools. Numerical models must have independent tests and documented units.

## Status

Foundation milestone: simulation primitives, deterministic stepping, baseline tests, Windows GUI shell, and CI workflow. Hardware profile and optimization constraints are now recorded as project requirements; GPU acceleration and physical-device benchmarking are future implementation milestones.
