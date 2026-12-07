//! Typed errors for `xnav-core`.

use thiserror::Error;

pub type Result<T> = std::result::Result<T, XnavError>;

#[derive(Debug, Error)]
pub enum XnavError {
    #[error("astrosat-core error: {0}")]
    Core(#[from] astrosat_core::CoreError),

    #[error("astrosat-fits error: {0}")]
    Fits(#[from] astrosat_fits::FitsError),

    #[error("astrosat-laxpc error: {0}")]
    Laxpc(#[from] astrosat_laxpc::LaxpcError),

    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),

    #[error("invalid parameter: {0}")]
    InvalidParam(String),

    #[error("insufficient data: {0}")]
    InsufficientData(String),

    #[error("numerical instability: {0}")]
    Numerical(String),

    #[error("pulsar ephemeris error: {0}")]
    Ephemeris(String),

    #[error("solver failed to converge: {0}")]
    Convergence(String),
}
