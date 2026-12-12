//! Optional mgcv-compatible null directions. Only the 10×10 symmetric penalty
//! crosses the LP64 C ABI. All observations and model fitting stay in Rust.
use super::{K, Matrix};
use anyhow::{Result, ensure};
use std::ffi::{CStr, c_char, c_int};
use std::sync::OnceLock;

#[link(name = "openblas")]
unsafe extern "C" {
    fn openblas_get_config() -> *const c_char;
    fn LAPACKE_dsyevr(
        layout: c_int,
        jobz: c_char,
        range: c_char,
        uplo: c_char,
        n: c_int,
        a: *mut f64,
        lda: c_int,
        vl: f64,
        vu: f64,
        il: c_int,
        iu: c_int,
        abstol: f64,
        m: *mut c_int,
        w: *mut f64,
        z: *mut f64,
        ldz: c_int,
        isuppz: *mut c_int,
    ) -> c_int;
}

pub(super) fn config() -> Result<&'static str> {
    static CONFIG: OnceLock<String> = OnceLock::new();
    let config = CONFIG.get_or_init(|| {
        // SAFETY: OpenBLAS returns a NUL-terminated library-owned configuration
        // string. Copy it once before any calls that use LAPACK integer arguments.
        unsafe { CStr::from_ptr(openblas_get_config()) }
            .to_string_lossy()
            .into_owned()
    });
    ensure!(
        !config.contains("USE64BITINT"),
        "GAM fitting requires LP64 OpenBLAS, found {config}"
    );
    Ok(config)
}

pub(super) fn null_directions(mut penalty: Matrix) -> Result<[[f64; K]; 2]> {
    config()?;
    const COLUMN_MAJOR: c_int = 102;
    const N: c_int = K as c_int;
    let mut count = 0;
    let mut eigenvalues = [0.0; K];
    let mut vectors: Matrix = [[0.0; K]; K];
    let mut support = [0; 2 * K];
    // Request the full spectrum, as in R's symmetric eigen(). Asking for only
    // two eigenpairs can select a different LAPACK algorithm at a repeated root.
    // SAFETY: the LP64 check precedes the call. A and Z are disjoint contiguous
    // K×K arrays with leading dimension K. A is symmetric, so its transpose is
    // identical. W and ISUPPZ hold K and 2*K entries for RANGE='A'.
    let info = unsafe {
        LAPACKE_dsyevr(
            COLUMN_MAJOR,
            b'V' as c_char,
            b'A' as c_char,
            b'L' as c_char,
            N,
            penalty.as_mut_ptr().cast(),
            N,
            0.0,
            0.0,
            0,
            0,
            0.0,
            &mut count,
            eigenvalues.as_mut_ptr(),
            vectors.as_mut_ptr().cast(),
            N,
            support.as_mut_ptr(),
        )
    };
    ensure!(
        info == 0 && count == N && vectors.iter().flatten().all(|x| x.is_finite()),
        "OpenBLAS DSYEVR failed for GAM penalty (info={info}, eigenpairs={count})"
    );
    // Each contiguous row in Rust is one Fortran column, ordered by increasing
    // eigenvalue. mgcv assigns .01 to the first and .1 to the second direction.
    Ok([vectors[0], vectors[1]])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::trends::{Basis, GamBackend, Population, dot};

    #[test]
    fn openblas_reads_fortran_columns_in_increasing_eigenvalue_order() {
        let mut matrix = [[0.0; K]; K];
        for (i, row) in matrix.iter_mut().enumerate() {
            row[i] = ((i + 4) % K) as f64;
        }
        let [low, high] = null_directions(matrix).unwrap();
        assert_eq!(low[K - 4].abs(), 1.0);
        assert_eq!(high[K - 3].abs(), 1.0);
    }

    #[test]
    fn openblas_shrinkage_tracks_both_backend_directions_on_irregular_grids() {
        for power in [1.0, 1.5, 2.0] {
            let knots = std::array::from_fn(|i| (i as f64).powf(power));
            let pop = Population {
                knots: Some(knots),
                ..Population::default()
            };
            let basis = Basis::new(&pop, GamBackend::Openblas).unwrap().unwrap();
            let raw: Matrix = serde_json::from_value(basis.audit["raw_penalty"].clone()).unwrap();
            let symmetric =
                std::array::from_fn(|i| std::array::from_fn(|j| (raw[i][j] + raw[j][i]) / 2.0));
            let directions = null_directions(symmetric).unwrap();
            let eigen = &basis.audit["raw_eigenvalues"];
            let scale = eigen[2].as_f64().unwrap() / eigen[K - 1].as_f64().unwrap();
            for (v, weight) in directions.iter().zip([0.01, 0.1]) {
                let applied = basis.penalty.map(|row| dot(&row, v));
                assert!((dot(v, &applied) / scale - weight).abs() < 1e-9);
            }
        }
    }
}
