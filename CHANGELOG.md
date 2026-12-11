# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- **Stall guard** (mirrors `ellalgo`'s `SolverStatus::Stalled`): the iterative
  solvers now stop once the iteration residual fails to decrease beyond
  floating-point resolution (`|prev - tol| <= f64::EPSILON * tol`) instead of
  spinning to `max_iters` for no gain. Added `Options::stall_guard` (default
  `true`), the `rootfinding::stalled` test, and `rootfinding::StallDetector`,
  which requires the test to hold on two consecutive iterations -- the ellipsoid
  volume is monotone but the root-finder residual is not, so a two-cycle can
  repeat a value once before improving again. Wired into `sequential_run`,
  `jacobi_mt_run`, and the single-threaded atomic path. A stalled stop returns
  `converged == false` with `niter < max_iters`, keeping it distinct from an
  iteration-cap stop.
