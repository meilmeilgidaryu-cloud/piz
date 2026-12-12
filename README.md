# PIZ — Integrated Physics Simulation Engine

PIZ is a Windows-first physics workbench built around a deterministic CPU reference solver, optional GPU acceleration, independently testable modules, and a native desktop GUI.

## Primary hardware target
- CPU: 5th-generation Intel Core i3 (Broadwell-class, including low-power dual-core models)
- GPU: NVIDIA GeForce GTX 1050 with 2 GB VRAM
- OS: Windows x64

CPU-only operation is mandatory. GPU acceleration is optional.

## Current foundation
- C++20 / CMake and a native Win32 desktop workbench
- Fixed-step simulation clock, particles and rigid bodies
- Uniform-grid broadphase, AABB narrowphase, sequential impulses and penetration correction
- GUI scene with selectable oriented rigid-body visuals, contact markers, pan/zoom, body creation and basic mass/static-state editing
- Unit and integration tests plus repeatable CSV performance benchmarks
- GitHub-hosted Windows x64 Actions build and artifacts

## Workbench controls
- Play/Pause, single simulation step, reset, add particles and add rigid body
- Left-click a rigid body to select it; selected body is outlined
- Mouse wheel zooms around the cursor; middle mouse drag pans the scene
- `S` toggles static/dynamic on the selected body
- `+` / `-` adjusts selected dynamic-body mass
- Arrow keys change the selected dynamic body's velocity
- Red markers show the most recently detected rigid-body contact points

## Performance policy
Keep a scalar CPU reference path, avoid oversubscribing a 2-core / 4-thread CPU, and base data-layout or SIMD optimization on repeatable measurements. Keep GPU transfers batched and asynchronous where practical. Treat 2 GB VRAM as a strict budget and always provide CPU fallback. Physical GTX 1050 validation must be performed on the actual device; a GitHub runner is not GPU validation.

## Build (Visual Studio 2022)
```powershell
cmake -S . -B build -A x64 -DPIZ_BUILD_TESTS=ON
cmake --build build --config Release --parallel
ctest --test-dir build -C Release --output-on-failure
```

## Performance benchmark
Run `piz_engine_benchmarks.exe` after building. It prints CSV median timings for sparse and dense uniform-grid broadphase scenarios and particle integration at 100, 1,000 and 5,000 objects. Results are informational, not flaky pass/fail gates. Compare Release builds on the target Core i3 under the same power profile.

## CI
All automated builds and tests use GitHub-hosted Windows runners. Self-hosted runners are not used.

## Roadmap
Improve multi-contact stability, add high-fidelity geometry and continuous collision detection, develop optional Direct3D 11 compute, and substantially advance the GUI with experiment controls, visualization, plots and export. Fluids, waves, gravity and electromagnetism will be separate testable modules with documented units.
