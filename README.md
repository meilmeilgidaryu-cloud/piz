# PIZ — Integrated Physics Simulation Engine

PIZ is a Windows-first physics workbench built around a deterministic CPU reference solver, optional GPU acceleration, independently testable modules, and a native desktop GUI.

## Primary hardware target
- CPU: 5th-generation Intel Core i3 (Broadwell-class, including low-power dual-core models)
- GPU: NVIDIA GeForce GTX 1050 with 2 GB VRAM
- OS: Windows x64

CPU-only operation is mandatory. GPU acceleration is optional.

## Current foundation
- C++20 / CMake and a native Win32 desktop workbench
- Fixed-step simulation clock, radius-based particle disks, 2D SPH fluid particles and oriented rigid bodies
- Uniform-grid broadphase, particle-circle contacts, AABB/OBB narrowphase, accumulated sequential impulses, configurable Coulomb friction and penetration correction
- Translational swept-AABB CCD for fast static/dynamic and dynamic/dynamic impacts
- GUI scene with selectable oriented rigid-body visuals, contact markers, pan/zoom, body creation and basic mass/static-state editing
- Unit and integration tests plus repeatable CSV performance benchmarks
- GitHub-hosted Windows x64 Actions build and artifacts

## Workbench controls
- Play/Pause, single simulation step, reset, add particles, add rigid body and add a 100-particle SPH fluid cluster
- Open **SPH settings** in the sidebar to edit smoothing length, boundary radius, rest density, pressure stiffness and viscosity at runtime
- Click **Wave pulse** or press P to excite the wave center; Shift-click inside the wave grid to excite a local point; press B to toggle fixed-zero and reflective boundaries without clearing the active wave
- Open **Wave settings** to edit grid width/height, cell spacing, wave speed and damping
- Left-click a rigid body to select it; selected body is outlined
- Mouse wheel zooms around the cursor; middle mouse drag pans the scene
- `S` toggles static/dynamic on the selected body
- `+` / `-` adjusts selected dynamic-body mass
- Arrow keys change the selected dynamic body's velocity
- Red markers show rigid-body contacts; cyan markers show particle-particle and particle-rigid contacts

## Current continuous-collision limits

CCD now advances translational motion through a globally time-ordered impact loop. After each impact, the remaining portion of the fixed step is reswept so transferred velocity can trigger further impacts (including simple multi-body chains). Rotating-shape sweeps remain deferred to the discrete OBB SAT path. Translational CCD now applies its impact impulse at the reconstructed AABB contact point, including angular effective mass and torque; Coulomb tangential friction is applied at the CCD impact point and bounded by the normal impulse; persistent/resting friction remains in the discrete solver. The scheduler has a bounded event budget and reports failure if that budget is exhausted; dense or highly constrained high-speed scenes still require additional stress testing. `SimulationSettings::friction` configures the non-negative Coulomb coefficient used by both CCD impacts and the discrete contact solver.

Particle disks collide with other particles and oriented rigid bodies through the uniform-grid broadphase. Circle-circle and circle-OBB contacts use restitution, Coulomb friction and mass-weighted positional correction; off-centre circle-OBB impulses also transfer angular response to dynamic rigid bodies. Particle collision paths are currently discrete (no particle CCD).

A separate 2D softened gravity-field module sums stationary point-mass sources using an inverse-square law, deterministic superposition and a configurable softening length to keep near-source samples finite. It provides acceleration samples to CPU callers; broad long-range acceleration for very large source populations is not yet tree-accelerated.

A separate 2D damped wave module solves the scalar wave equation on a fixed 2D grid with a second-order finite-difference integrator, fixed-zero or reflective zero-normal-gradient boundaries, impulse sources and a 2D CFL stability check. It advances on the main fixed-step clock; the workbench configures a 65x49 field on the first Wave pulse button click or P keypress, then renders signed displacement as a blue-to-orange heat field. An inactive, unconfigured wave field adds no per-step solver work.

A separate 2D SPH module computes particle density with a poly6 kernel, non-negative equation-of-state pressure with a spiky gradient, and symmetric pairwise viscosity using uniform-grid neighbors. It advances on the same fixed-step clock as the main Simulation and is rendered as a distinct teal particle layer in the workbench. It is coupled to rigid-body OBB boundaries through the existing circle/OBB impulse solver, including restitution, Coulomb friction and contact telemetry. The boundary sampling radius is independently configurable through `SphFluidSettings2D::boundary_particle_radius` (default 0.1) rather than being tied to the smoothing length. The density estimate does not yet include boundary-sample contributions, so wall-adjacent density correction remains a future accuracy improvement.

## Performance policy
Keep a scalar CPU reference path, avoid oversubscribing a 2-core / 4-thread CPU, and base data-layout or SIMD optimization on repeatable measurements. Keep GPU transfers batched and asynchronous where practical. Treat 2 GB VRAM as a strict budget and always provide CPU fallback. Physical GTX 1050 validation must be performed on the actual device; a GitHub runner is not GPU validation.

## Build (Visual Studio 2022)
```powershell
cmake -S . -B build -A x64 -DPIZ_BUILD_TESTS=ON
cmake --build build --config Release --parallel
ctest --test-dir build -C Release --output-on-failure
```

## Performance benchmark
Run `piz_engine_benchmarks.exe` after building. It prints CSV median timings for sparse uniform-grid broadphase, a same-cell 1,000-proxy workload swept across cell sizes 0.10–2.00, particle integration (100 through 10,000 particles), sparse rigid-body simulation (100 through 1,000 bodies), and dense collision workloads. Rigid-body collision-pipeline scenes use 100, 400 and 900 bodies, execute narrowphase detection plus six sequential-impulse solver iterations, and verify contact counts against an independent all-pairs AABB-overlap count. Particle-circle scenes use 100, 400 and 900 particles and independently verify the reported contact count against all-pairs circle geometry. Particle-rigid scenes use the same particle counts against a static OBB floor and independently verify the reported count against circle-to-OBB distance. Sparse particle-rigid scenes use 100, 1,000 and 5,000 particles separated from a static OBB and measure repeated contact-free fixed-step calls, including the no-contact state cache. SPH scenes use 100, 400 and 900 fluid particles and report broadphase candidate pairs versus pairs inside the smoothing length. Wave-field scenes benchmark 64x48, 128x96 and 256x192 grids in both fixed-zero and reflective modes, report interior nodes updated and non-zero displacement nodes, and run at a CFL-stable time step. Gravity-field benchmarks sample 4,096 query positions against 1, 8, 32 and 128 softened point masses. These checks ensure that the timings represent real interactions rather than only broadphase false positives. Broadphase rows report cell size, candidate-pair count and actual AABB-overlap count. The grid filters non-overlapping AABBs before emitting pairs, including in the oversized-proxy fallback. The same-cell geometry is identical across the cell-size sweep, so candidate reduction can be compared against the extra grid-entry and sorting cost. Results are informational, not flaky pass/fail gates. Compare Release builds on the target Core i3 under the same power profile; generic GitHub-hosted runner timings are not target-hardware certification.

## CI
All automated builds and tests use GitHub-hosted Windows runners. Self-hosted runners are not used.

## Roadmap
Add rotational CCD and angular impact impulses, stress-test the bounded multi-impact scheduler, improve multi-contact stability, add high-fidelity geometry, develop optional Direct3D 11 compute, and substantially advance the GUI with experiment controls, visualization, plots and export. Fluids, waves, gravity and electromagnetism will be separate testable modules with documented units.
