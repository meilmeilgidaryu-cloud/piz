# Hardware Target and Optimization Policy

## Reference machine

PIZ development and acceptance decisions use this baseline:

| Component | Target |
|---|---|
| CPU | Intel Core i3, 5th generation (Broadwell; include low-power dual-core models in performance testing) |
| GPU | NVIDIA GeForce GTX 1050, 2 GB dedicated VRAM |
| OS | Windows 10/11 x64 |
| Build | MSVC x64, C++20 |

This is a constrained target, not a claim that every workload will run in real time. Workload limits and measured performance must be reported rather than hidden.

## Execution policy

1. CPU-only mode is mandatory and is the reference for numerical correctness.
2. GPU mode is optional. Lack of a supported adapter, driver, or GPU memory must not prevent startup or simulation.
3. Automatic mode chooses a backend only after capability checks and workload-size thresholds. Tiny jobs stay on CPU to avoid dispatch and transfer overhead.
4. Hybrid execution is introduced per solver/module only when dependencies and synchronization costs are understood. Do not split tightly coupled solver iterations across CPU/GPU by default.

## CPU constraints

- Assume as little as 2 physical cores / 4 logical threads.
- Use bounded worker counts and leave capacity for the GUI, audio/system tasks, and OS.
- Keep a scalar implementation available.
- Enable AVX2/FMA only through runtime CPU feature detection; never compile the entire application with an unconditional AVX2 requirement.
- Prefer structure-of-arrays for large particle batches and benchmark cache behavior.
- Use fixed-step simulation with explicit overload handling and observable dropped/backlogged time.

## GPU / VRAM constraints

- GTX 1050 2 GB is the reference discrete GPU.
- Initial Windows compute-backend candidate: Direct3D 11 compute shaders (DirectCompute).
- Query adapter identity, feature support, and available dedicated memory at runtime.
- Reserve VRAM headroom for the desktop compositor, display surfaces, and other applications. Use a configurable PIZ budget rather than assuming all 2 GB is available.
- Batch uploads and readbacks; keep intermediate solver data resident on the GPU where possible.
- Use bounded allocations, tiled/chunked workloads, and graceful CPU fallback on allocation or device errors.
- Do not make CUDA Toolkit a mandatory user dependency for the initial GPU path.

## Rendering and GUI

- Keep the desktop UI responsive independently of simulation throughput.
- Prefer a lightweight 2D renderer and optional 3D visualization quality levels.
- Avoid large textures, excessive post-processing, and unnecessary frame-buffer copies.
- Provide controls for CPU / GPU / Auto mode and expose the selected backend and memory use.

## Current CCD coverage and limits

The solver advances translational motion through a globally time-ordered swept-AABB event loop covering static/dynamic and dynamic/dynamic pairs. After each impact, it recomputes candidate times over the remaining portion of the fixed step, allowing transferred velocity to produce subsequent impacts in the same step. The event loop has a bounded iteration budget and reports failure when exhausted. Rotational sweeps remain unsupported; rotating bodies are skipped by translational CCD and are handled by the discrete OBB SAT path. For translational sweeps, the impact impulse uses a reconstructed AABB contact point and angular effective mass, so off-centre impacts can generate spin. Coulomb tangential friction is now applied at translational CCD impact points using the same angular effective-mass model; friction is clamped by the normal impulse. Discrete contact solving still handles resting and persistent tangential contacts. Multi-impact chains, simultaneous contacts, dense scenes, and event-budget exhaustion require continued stress testing.

## Validation gates

- CPU correctness tests run on every CI build.
- GPU kernels require CPU-reference comparison tests with documented tolerances.
- GPU runtime tests and performance benchmarks must run on a physical GTX 1050 2 GB machine; hosted/self-hosted CI without that exact GPU cannot certify target performance.
- Record particle/body counts, timestep, solver settings, frame time, simulation time, CPU utilization, GPU utilization, and dedicated VRAM use for benchmarks.
- Report median and high-percentile timings; do not claim an optimization without before/after measurements.

## Out of scope for baseline acceptance

- Requiring a modern high-core-count CPU.
- Requiring more than 2 GB VRAM.
- Requiring CUDA installation for CPU mode or initial application startup.
- Treating successful compilation on a generic Windows runner as proof of GTX 1050 runtime compatibility.
