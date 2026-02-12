# N-Body Gravitational Simulation

A gravitational N-Body simulation implemented in C, featuring both a serial version and a parallelized version using POSIX threads (pthreads). Developed as a group project for the **MI-CAD** (Advanced Computing) course.

## Overview

The simulation models gravitational interactions between N bodies in 2D/3D space using Newton's law of universal gravitation. Bodies are initialized randomly and their positions, velocities, and accelerations are computed over thousands of time steps.

## Implementations

### Serial Version (`nbody-serial2.c`)
- Single-threaded sequential implementation
- Baseline for performance comparison

### Parallel Version (`nbody-threads.c`)
- Multi-threaded using **pthreads** (8 worker threads)
- Work decomposition: each thread computes accelerations for a chunk of bodies
- Synchronization via `pthread_barrier_t` between computation phases
- Thread 0 handles position/velocity updates and collision resolution after barrier sync

## Features

- Gravitational force computation between all body pairs
- Velocity and position integration
- Collision detection and resolution
- NaN validation for numerical stability
- Configurable number of bodies, time steps, and window dimensions

## Compilation

```bash
# Serial version
gcc -o nbody-serial nbody-serial2.c -lm

# Parallel version
gcc -o nbody-threads nbody-threads.c -lm -lpthread
```

## Usage

```bash
# Default: 15 bodies, 30000 steps
./nbody-serial

# Custom parameters
./nbody-serial [numBodies] [numSteps] [windowWidth] [windowHeight]
./nbody-threads [numBodies] [numSteps] [windowWidth] [windowHeight]
```

## Technical Details

- **Language:** C
- **Parallelism:** POSIX Threads (pthreads)
- **Synchronization:** Barrier-based sync between computation phases
- **Algorithm:** Direct N-body (O(n²) per time step)

## Documentation

See `MI_CAD_GROUP14_WORK.pdf` for the full project report including performance analysis and speedup measurements.
