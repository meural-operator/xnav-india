//! Native AstroSat FITS ingestion for XNAV (LAXPC Format A/B, CZTI Q0–Q3 with energy filtering,
//! official `.orb` ground-truth orbits, and automatic raw Level-1 LAXPC reduction via `astrosat-laxpc`).

use std::path::Path;

use astrosat_core::orbit::{OrbitState, OrbitTable};
use astrosat_fits::{FitsFile, HduKind};
use astrosat_laxpc::pipeline::{run_pipeline, PipelineConfig};
use astrosat_laxpc::types::LaxpcUnit;
use serde::{Deserialize, Serialize};

use crate::error::{Result, XnavError};

/// Loaded raw spacecraft event stream ready for XNAV processing.
#[derive(Debug, Clone)]
pub struct LoadedEventStream {
    pub instrument: String,
    pub object: String,
    pub obs_id: String,
    pub ra_obj_deg: Option<f64>,
    pub dec_obj_deg: Option<f64>,
    /// Sorted raw spacecraft UTC MET event timestamps (seconds since MJD 55197.0).
    pub raw_times_s: Vec<f64>,
    pub energy_filter_kev: Option<(f64, f64)>,
}

/// Optional withheld ground-truth spacecraft orbit (NEVER passed into the XNAV solver — used ONLY for scoring!).
#[derive(Debug, Clone)]
pub struct GroundTruthOrbit {
    pub path: String,
    pub table: OrbitTable,
}

impl GroundTruthOrbit {
    pub fn open(path: impl AsRef<Path>) -> Result<Self> {
        let table = OrbitTable::from_fits(path.as_ref())?;
        Ok(Self {
            path: path.as_ref().display().to_string(),
            table,
        })
    }

    pub fn state_at(&self, t_utc_s: f64) -> Result<OrbitState> {
        Ok(self.table.interpolate(t_utc_s)?)
    }
}

/// Summary metadata of an ingested event file.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct IngestSummary {
    pub instrument: String,
    pub object: String,
    pub obs_id: String,
    pub n_events: usize,
    pub t_start_s: f64,
    pub t_stop_s: f64,
    pub span_s: f64,
    pub energy_filter_kev: Option<(f64, f64)>,
}

impl LoadedEventStream {
    pub fn summary(&self) -> IngestSummary {
        let t_start_s = self.raw_times_s.first().copied().unwrap_or(0.0);
        let t_stop_s = self.raw_times_s.last().copied().unwrap_or(0.0);
        IngestSummary {
            instrument: self.instrument.clone(),
            object: self.object.clone(),
            obs_id: self.obs_id.clone(),
            n_events: self.raw_times_s.len(),
            t_start_s,
            t_stop_s,
            span_s: (t_stop_s - t_start_s).max(0.0),
            energy_filter_kev: self.energy_filter_kev,
        }
    }
}

/// Load raw spacecraft event timestamps from any AstroSat LAXPC (Format A/B) or CZTI (Q0–Q3) Level-2 FITS file.
///
/// Automatically detects CZTI quadrant HDUs (`Q0..Q3`) vs LAXPC `EVENT`/`EVENTS` HDUs, applies optional
/// `energy_kev = Some((emin, emax))` filtering (critical for boosting CZTI Crab SNR in `20–100 keV`!),
/// discards non-finite values, and sorts timestamps ascending.
pub fn load_astrosat_events(
    path: impl AsRef<Path>,
    energy_kev: Option<(f64, f64)>,
) -> Result<LoadedEventStream> {
    let fits = FitsFile::open(path.as_ref())?;

    let get_str = |key: &str| -> String {
        for h in fits.iter_hdus() {
            if let Some(s) = h.header().get_str(key) {
                let t = s.trim();
                if !t.is_empty() {
                    return t.to_string();
                }
            }
        }
        "UNKNOWN".to_string()
    };
    let get_f64 = |key: &str| -> Option<f64> {
        for h in fits.iter_hdus() {
            if let Some(v) = h.header().get_f64(key) {
                if v.is_finite() {
                    return Some(v);
                }
            }
        }
        None
    };

    let object = get_str("OBJECT");
    let obs_id = get_str("OBS_ID");
    let ra_obj_deg = get_f64("RA_OBJ").or_else(|| get_f64("RA_PNT"));
    let dec_obj_deg = get_f64("DEC_OBJ").or_else(|| get_f64("DEC_PNT"));

    // Check if CZTI (Q0..Q3 HDUs exist)
    let has_quads = ["Q0", "Q1", "Q2", "Q3"]
        .iter()
        .any(|q| fits.hdu_by_name(q).is_ok());

    let mut raw_times = Vec::new();
    let instrument;

    if has_quads {
        instrument = "CZTI".to_string();
        for q in ["Q0", "Q1", "Q2", "Q3"] {
            if let Ok(hdu) = fits.hdu_by_name(q) {
                let bt = hdu.as_bintable()?;
                let t_col = if bt.column_index("Time").is_some() {
                    "Time"
                } else {
                    "TIME"
                };
                let times = bt.read_col_f64(t_col)?;
                if let Some((emin, emax)) = energy_kev {
                    let e_col = if bt.column_index("ENERGY").is_some() {
                        Some("ENERGY")
                    } else if bt.column_index("Energy").is_some() {
                        Some("Energy")
                    } else {
                        None
                    };
                    if let Some(ec) = e_col {
                        let energies = bt.read_col_f64(ec)?;
                        for (&t, &e) in times.iter().zip(&energies) {
                            if t.is_finite() && e.is_finite() && e >= emin && e <= emax {
                                raw_times.push(t);
                            }
                        }
                    } else {
                        raw_times.extend(times.into_iter().filter(|t| t.is_finite()));
                    }
                } else {
                    raw_times.extend(times.into_iter().filter(|t| t.is_finite()));
                }
            }
        }
    } else {
        let instr_hdr = get_str("INSTRUME");
        instrument = if instr_hdr == "UNKNOWN" {
            "LAXPC".to_string()
        } else {
            instr_hdr
        };
        let hdu = fits
            .hdu_by_name("EVENT")
            .or_else(|_| fits.hdu_by_name("EVENTS"))
            .or_else(|_| {
                fits.iter_hdus()
                    .find(|h| *h.kind() == HduKind::BinTable)
                    .ok_or_else(|| astrosat_fits::FitsError::HduNotFound("EVENT".into()))
            })?;
        let bt = hdu.as_bintable()?;
        let t_col = if bt.column_index("TIME").is_some() {
            "TIME"
        } else {
            "Time"
        };
        let times = bt.read_col_f64(t_col)?;
        if let Some((emin, emax)) = energy_kev {
            if bt.column_index("Energy").is_some() || bt.column_index("ENERGY").is_some() {
                let ec = if bt.column_index("Energy").is_some() {
                    "Energy"
                } else {
                    "ENERGY"
                };
                let energies = bt.read_col_f64(ec)?;
                for (&t, &e) in times.iter().zip(&energies) {
                    if t.is_finite() && e.is_finite() && e >= emin && e <= emax {
                        raw_times.push(t);
                    }
                }
            } else {
                raw_times.extend(times.into_iter().filter(|t| t.is_finite()));
            }
        } else {
            raw_times.extend(times.into_iter().filter(|t| t.is_finite()));
        }
    }

    if raw_times.is_empty() {
        return Err(XnavError::InsufficientData(format!(
            "no valid photon timestamps found in {}",
            path.as_ref().display()
        )));
    }
    raw_times.sort_unstable_by(f64::total_cmp);

    Ok(LoadedEventStream {
        instrument,
        object,
        obs_id,
        ra_obj_deg,
        dec_obj_deg,
        raw_times_s: raw_times,
        energy_filter_kev: energy_kev,
    })
}

/// Directly reduce a raw AstroSat LAXPC Level-1 orbit directory in-process via `astrosat-laxpc`,
/// writing Format A `level2.event.fits` and ground-truth `AstroSat.orb` into `out_dir`.
pub fn reduce_raw_laxpc_l1(
    l1_dir: impl AsRef<Path>,
    out_dir: impl AsRef<Path>,
    caldb_dir: Option<&Path>,
) -> Result<(std::path::PathBuf, std::path::PathBuf)> {
    std::fs::create_dir_all(out_dir.as_ref())?;
    let cfg = PipelineConfig {
        input_dir: Some(l1_dir.as_ref().to_path_buf()),
        output_dir: out_dir.as_ref().to_path_buf(),
        units: vec![LaxpcUnit::Lxp10, LaxpcUnit::Lxp20, LaxpcUnit::Lxp30],
        caldb_dir: caldb_dir.map(|p| p.to_path_buf()),
        write_format_a_combined: true,
        write_format_b_events: false,
        write_orbit_file: true,
        ..PipelineConfig::default()
    };

    let res = run_pipeline(&cfg)?;
    let evn = res.format_a_event_fits_path.ok_or_else(|| {
        XnavError::InsufficientData("astrosat-laxpc did not emit Format A level2.event.fits".into())
    })?;
    let orb = res.orbit_fits_path.ok_or_else(|| {
        XnavError::InsufficientData("astrosat-laxpc did not emit AstroSat.orb".into())
    })?;
    Ok((evn, orb))
}
