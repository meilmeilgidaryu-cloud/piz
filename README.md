# PIZ — Integrated Physics Simulation Engine

PIZ is a Windows-first, extensible physics simulation workbench. The project is being built incrementally around a deterministic simulation core, independently testable physics modules, and a native desktop GUI.

## Current foundation

- C++20 and CMake
- Deterministic fixed-step simulation clock
- 2D vector and particle primitives
- Semi-implicit Euler integration and uniform gravity
- Native Win32 desktop application on Windows
- CTest-based unit tests
- GitHub Actions on a Windows self-hosted runner

## Build (Visual Studio 2022)

```powershell
cmake -S . -B build -A x64 -DPIZ_BUILD_TESTS=ON
cmake --build build --config Release --parallel
ctest --test-dir build -C Release --output-on-failure
```

## Windows runner

The workflow targets a self-hosted Windows x64 runner with CMake and Visual Studio 2022 C++ build tools installed. Add the labels `self-hosted`, `Windows`, and `X64` to that runner.

## Architecture direction

The engine will grow through isolated modules for particles, rigid bodies, collision detection/response, fluids, waves, gravity, and electromagnetism. The GUI will expose experiment setup, solver settings, live 2D/3D visualization, plots, and measurement/export tools. Numerical models must have independent tests and documented units.

## Status

Foundation milestone: simulation primitives, deterministic stepping, baseline tests, Windows GUI shell, and CI workflow.
