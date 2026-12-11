//! # Ginger-rs
//!
//! This crate provides implementations of polynomial root finding algorithms.
//!
//! ## Modules
//!
//! * `aberth` - Implements the Aberth method for finding the roots of a polynomial.
//! * `horner` - Implements Horner's method for polynomial evaluation.
//! * `matrix2` - Implements a simple 2x2 matrix.
//! * `rootfinding` - Implements the Bairstow's method for finding the roots of a polynomial.
//! * `autocorr` - Implements Bairstow's method for palindromic (auto-correlation) polynomials.
//! * `solve` - Facade entry points that auto-select the execution policy.
//! * `leja_order` - Implements the Leja ordering.
//! * `scaling` - Coefficient scaling for scale-invariant convergence.
//! * `seqlock` - Atomic pairs backing the decoupled multi-threading policy.
//! * `vector2` - Implements a simple 2D vector.
//! * `vector2_ref` - Implements a simple 2D vector reference.
//! * `logger` - File-backed logging helper (parity with ginger-cpp's spdlog wrapper).
//! * `robin` - Robin Hood cycle iteration used by the atomic policy.
//! * `thread_pool` - Minimal fixed-size thread pool.

/// This module provides precomputed low-discrepancy sequence table lookups.
pub mod tables;

/// This module implements the Aberth method for finding the roots of a polynomial.
pub mod aberth;

/// This module implements Horner's method for polynomial evaluation.
pub mod horner;

/// This module implements a simple 2x2 matrix.
pub mod matrix2;

/// This module implements the Bairstow's method for finding the roots of a polynomial.
pub mod rootfinding;

/// This module implements Bairstow's method for auto-correlation (palindromic) polynomials.
pub mod autocorr;

/// This module provides the execution policies (sequential / Jacobi-MT / atomic).
pub mod execution_policy;

/// This module provides the facade entry points with auto policy selection.
pub mod solve;

/// This module implements the Leja ordering.
pub mod leja_order;

/// This module provides file-backed logging (parity with ginger-cpp).
pub mod logger;

/// This module provides the Robin Hood cycle iteration data structure.
pub mod robin;

/// This module provides a minimal fixed-size thread pool.
pub mod thread_pool;

/// This module provides coefficient scaling for scale-invariant convergence.
pub mod scaling;

/// This module provides seqlock-based atomic pairs for the atomic multi-threading method.
pub mod seqlock;

/// This module implements a simple 2D vector.
pub mod vector2;

/// This module implements a simple 2D vector reference.
pub mod vector2_ref;

pub use crate::aberth::{
    aberth, aberth_atomic, aberth_autocorr, aberth_autocorr_atomic, aberth_autocorr_mt, aberth_mt,
    initial_aberth, initial_aberth_autocorr, poly_from_autocorr_roots, poly_from_roots,
};
pub use crate::autocorr::{
    extract_autocorr, initial_autocorr, pbairstow_autocorr, pbairstow_autocorr_atomic,
    pbairstow_autocorr_mt, poly_from_autocorr_factors,
};
pub use crate::execution_policy::{should_parallelize, AtomicCell, PARALLEL_THRESHOLD};
pub use crate::horner::{horner_eval_c, horner_eval_f};
pub use crate::logger::log_with_spdlog;
pub use crate::matrix2::Matrix2;
pub use crate::robin::Robin;
pub use crate::rootfinding::{
    bairstow, delta, delta1, delta_scalar, horner, horner_eval, initial_guess, make_adjoint,
    makeadjoint, pbairstow_even, pbairstow_even_atomic, pbairstow_even_mt,
    poly_from_quadratic_factors, stalled, suppress, suppress2, suppress_old, Options,
    StallDetector, Vec2,
};
pub use crate::scaling::{derivative_coeffs, residual_scale, scaled_coeffs};
pub use crate::seqlock::{AtomicComplex, AtomicVec2};
pub use crate::solve::{
    solve_aberth, solve_aberth_autocorr, solve_pbairstow_autocorr, solve_pbairstow_even, SolveMode,
};
pub use crate::thread_pool::{get_thread_pool, ThreadPool};
pub use crate::vector2::Vector2;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn it_works() {
        let a = Vector2::<f64>::new(1.2, 2.3);
        a.scale(3.4);
        a.unscale(3.4);
        println!("{:?}", a.norm_sqr());
        println!("{:?}", a.l1_norm());

        let b = Vector2::<f64>::new(3.4, 4.5);
        println!("{:?}", a + b);
        println!("{:?}", a - b);

        let mut a = Vector2::<f64>::new(4.2, 5.3);
        a += b;
        a -= b;
        a *= 3.4;
        a /= 3.4;
        println!("{:?}", -a);
        println!("{:?}", a * 3.4);
        println!("{:?}", 3.4 * a);
        println!("{:?}", a / 3.4);

        let mm = Vector2::<Vector2<f64>>::new(a, b);
        println!("{:?}", mm);

        let mm = Matrix2::<f64>::new(a, b);
        println!("{:?}", mm);

        let b = Vector2::<i32>::new(42, 53);
        println!("{:?}", b % 3);

        let options = Options {
            max_iters: 2000,
            tolerance: 1e-12,
            tol_ind: 1e-15,
            stall_guard: true,
        };

        let coeffs = vec![10.0, 34.0, 75.0, 94.0, 150.0, 94.0, 75.0, 34.0, 10.0];

        let mut vrs = initial_guess(&coeffs);
        let (niter, _found) = pbairstow_even(&coeffs, &mut vrs, &options);
        println!("{niter}");

        let mut vrs = initial_guess(&coeffs);
        let (niter, _found) = pbairstow_even_mt(&coeffs, &mut vrs, &options);
        println!("{niter}");

        let mut vrs = initial_autocorr(&coeffs);
        let (niter, _found) = pbairstow_autocorr(&coeffs, &mut vrs, &options);
        println!("{niter}");

        let mut vrs = initial_autocorr(&coeffs);
        let (niter, _found) = pbairstow_autocorr_mt(&coeffs, &mut vrs, &options);
        println!("{niter}");

        let mut zs = initial_aberth(&coeffs);
        let (niter, _found) = aberth(&coeffs, &mut zs, &options);
        println!("{niter}");

        let mut zs = initial_aberth(&coeffs);
        let (niter, _found) = aberth_mt(&coeffs, &mut zs, &options);
        println!("{niter}");
    }
}
