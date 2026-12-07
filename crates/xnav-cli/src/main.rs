//! XNAV-India CLI (`xnav`): Autonomous X-Ray Pulsar Navigation & Orbit Determination
//! built on the validated `astrosat-rs` Level-1 -> Level-2 & JPL DE405 SDK.

use std::path::PathBuf;

use anyhow::{bail, Result};
use clap::{Parser, Subcommand};
use xnav_core::{
    builtin_catalog, compute_gdop, default_deep_space_constellation, find_builtin_pulsar,
    parse_tempo2_par, reduce_raw_laxpc_l1, run_deep_space_simulation, run_monte_carlo_simulation,
    run_real_flight_xnav, DynamicsModel, FlightXnavRequest, MissionScenario, SimConfig,
    SolverConfig, ToaConfig,
};

#[derive(Debug, Parser)]
#[command(
    name = "xnav",
    version,
    about = "XNAV-India: Autonomous X-Ray Pulsar Navigation & Deep-Space Orbit Solver (built on astrosat-rs)"
)]
struct Cli {
    /// Emit machine-readable JSON output to stdout.
    #[arg(long, global = true)]
    json: bool,

    #[command(subcommand)]
    command: Command,
}

#[derive(Debug, Subcommand)]
enum Command {
    /// Solve spacecraft orbit & clock drift from real AstroSat LAXPC or CZTI pulsar telemetry.
    Solve {
        /// Input AstroSat Level-2 FITS event file (LAXPC Format A/B or CZTI Q0-Q3) OR raw LAXPC L1 orbit directory.
        #[arg(short, long)]
        input: PathBuf,

        /// Path to JPL DE405 ephemeris (`JPLEPH.405`). Falls back to built-in analytical if omitted.
        #[arg(long)]
        ephem: Option<PathBuf>,

        /// Optional withheld ground-truth orbit FITS (`.orb`) used strictly for blind scoring & perturbation seeding.
        #[arg(long)]
        truth_orb: Option<PathBuf>,

        /// Optional CALDB directory when reducing raw LAXPC Level-1 directly.
        #[arg(long)]
        caldb: Option<PathBuf>,

        /// Pulsar name in built-in catalog (e.g. "Crab Pulsar (Jan 2016)", "Crab Pulsar (Oct 2018)", "Cen X-3").
        #[arg(long, default_value = "Crab Pulsar (Jan 2016)")]
        pulsar: String,

        /// Optional TEMPO2 `.par` ephemeris file (overrides `--pulsar`).
        #[arg(long)]
        par: Option<PathBuf>,

        /// Optional energy filter minimum (keV, e.g. 20 for CZTI Crab).
        #[arg(long)]
        emin: Option<f64>,

        /// Optional energy filter maximum (keV, e.g. 100 for CZTI Crab).
        #[arg(long)]
        emax: Option<f64>,

        /// Sub-orbit TOA slice length in seconds (default 60 for LAXPC, 180 for CZTI).
        #[arg(long, default_value_t = 60.0)]
        slice_sec: f64,

        /// Minimum photons per TOA slice.
        #[arg(long, default_value_t = 20_000)]
        min_photons: usize,

        /// Initial blind position error injected for benchmark (km).
        #[arg(long, default_value_t = 200.0)]
        init_pos_err_km: f64,

        /// Initial blind velocity error injected for benchmark (m/s).
        #[arg(long, default_value_t = 30.0)]
        init_vel_err_ms: f64,

        /// Initial clock bias perturbation (us).
        #[arg(long, default_value_t = 400.0)]
        init_clock_bias_us: f64,

        /// Enable unbinned Photon-MLE TOA refinement.
        #[arg(long)]
        photon_mle: bool,

        /// Disable Pass-2 orbit-aided re-folding.
        #[arg(long)]
        no_refold: bool,

        /// Strict zero-truth-orbit template mode (uses only catalog/TEMPO2 ephemeris + synthetic template).
        #[arg(long)]
        strict_blind: bool,

        /// Optional explicit initial inertial state `x_km,y_km,z_km,vx_kms,vy_kms,vz_kms` (allows solving with NO --truth-orb).
        #[arg(long, allow_hyphen_values = true)]
        init_state: Option<String>,

        /// Optional JSON output path for full report (including waterfalls & orbit tracks).
        #[arg(short, long)]
        output: Option<PathBuf>,
    },

    /// Run a deep-space multi-pulsar XNAV simulation (AstroSat LEO / Chandrayaan Lunar / Aditya-L1 / Mangalyaan Mars).
    Simulate {
        /// Scenario: `leo`, `lunar`, `aditya_l1`, or `mars`.
        #[arg(short, long, default_value = "mars")]
        scenario: String,

        /// Override detector effective area (cm^2).
        #[arg(long)]
        area_cm2: Option<f64>,

        /// Override initial blind 3D position perturbation (km).
        #[arg(long)]
        init_pos_err_km: Option<f64>,

        /// Override dwell duration per pulsar (seconds).
        #[arg(long)]
        dwell_sec: Option<f64>,

        /// Override number of sequential pulsar dwells.
        #[arg(long)]
        n_dwells: Option<usize>,

        /// Number of injected cosmic-ray / SAA outlier spikes.
        #[arg(long)]
        outliers: Option<usize>,

        /// Optional JSON report output path.
        #[arg(short, long)]
        output: Option<PathBuf>,
    },

    /// Run an N-seed randomized 3D Monte Carlo statistical verification campaign (Rayon-parallelized).
    MonteCarlo {
        /// Scenario: `leo`, `lunar`, `aditya_l1`, or `mars`.
        #[arg(short, long, default_value = "mars")]
        scenario: String,

        /// Number of randomized 3D trials (default 50).
        #[arg(short = 'n', long, default_value_t = 50)]
        trials: usize,

        /// Override detector effective area (cm^2).
        #[arg(long)]
        area_cm2: Option<f64>,

        /// Override initial blind 3D position perturbation magnitude (km).
        #[arg(long)]
        init_pos_err_km: Option<f64>,

        /// Override number of injected 15-sigma cosmic-ray spikes per trial.
        #[arg(long)]
        outliers: Option<usize>,

        /// Optional JSON report output path.
        #[arg(short, long)]
        output: Option<PathBuf>,
    },

    /// Compute 3D GDOP & theoretical Cramér–Rao Lower Bound (CRLB) for a pulsar constellation.
    Gdop {
        /// Integration time per pulsar (seconds).
        #[arg(long, default_value_t = 1800.0)]
        obs_sec: f64,

        /// Detector effective area (cm^2).
        #[arg(long, default_value_t = 1800.0)]
        area_cm2: f64,

        /// Diffuse X-ray background flux (ph/cm^2/s; focused X-ray optics ~2.5e-4).
        #[arg(long, default_value_t = 2.5e-4)]
        bkg: f64,
    },

    /// List built-in XNAV navigation pulsars (SEXTANT MSPs + AstroSat Flight Beacons).
    Catalog,

    /// Launch the interactive XNAV-India Mission Control web dashboard.
    Ui {
        /// Host to bind (default `127.0.0.1`).
        #[arg(long, default_value = "127.0.0.1")]
        host: String,

        /// Port to bind (default `8090`).
        #[arg(short, long, default_value_t = 8090)]
        port: u16,

        /// Base directory for auto-detecting local AstroSat flight datasets & JPL DE405 ephemeris.
        #[arg(long, default_value = "./data")]
        data_root: PathBuf,
    },
}

fn main() -> Result<()> {
    tracing_subscriber::fmt()
        .with_env_filter(
            tracing_subscriber::EnvFilter::try_from_default_env()
                .unwrap_or_else(|_| tracing_subscriber::EnvFilter::new("warn")),
        )
        .with_writer(std::io::stderr)
        .init();

    let cli = Cli::parse();

    match cli.command {
        Command::Catalog => {
            let cat = builtin_catalog();
            if cli.json {
                println!("{}", serde_json::to_string_pretty(&cat)?);
            } else {
                println!(
                    "{:<22} {:<26} {:>9} {:>9} {:>10}  CATEGORY",
                    "PULSAR", "ALIAS", "RA (deg)", "DEC (deg)", "P0 (ms)"
                );
                println!("{}", "-".repeat(110));
                for p in &cat {
                    println!(
                        "{:<22} {:<26} {:>9.4} {:>9.4} {:>10.4}  {}",
                        p.name,
                        p.alias,
                        p.ra_deg,
                        p.dec_deg,
                        p.period_s() * 1000.0,
                        p.category
                    );
                }
            }
        }

        Command::Gdop {
            obs_sec,
            area_cm2,
            bkg,
        } => {
            let cons = default_deep_space_constellation();
            let rep = compute_gdop(&cons, obs_sec, area_cm2, bkg)?;
            if cli.json {
                println!("{}", serde_json::to_string_pretty(&rep)?);
            } else {
                println!("=== XNAV-India 4-Pulsar Constellation GDOP & CRLB ===");
                println!(
                    "  Detector Area : {:.0} cm² | Dwell: {:.0} s | Rating: {}",
                    rep.detector_area_cm2, rep.obs_sec_per_pulsar, rep.rating
                );
                if let Some(p) = rep.pdop_3d {
                    println!("  3D PDOP       : {:.3}", p);
                }
                if let Some(g) = rep.gdop_4d {
                    println!("  4D GDOP       : {:.3}", g);
                }
                if let Some(c3) = rep.crlb_3d_known_clock_km {
                    println!("  3D CRLB (known clock)   : {:.2} km", c3);
                }
                if let Some(c4) = rep.crlb_3d_unknown_clock_km {
                    println!(
                        "  3D CRLB (unknown clock) : {:.2} km (clock σ = {:.2} µs)",
                        c4,
                        rep.crlb_clock_us.unwrap_or(0.0)
                    );
                }
                println!("  Min Angular Separation  : {:.1}°", rep.min_separation_deg);
                println!("\n  Per-Pulsar Line-of-Sight CRLB:");
                for p in &rep.pulsars {
                    println!(
                        "    - {:<18} (P={:>7.3} ms): σ_TOA = {:>6.2} µs  |  σ_LOS = {:>5.2} km",
                        p.name, p.period_ms, p.crlb_toa_us, p.crlb_range_km
                    );
                }
            }
        }

        Command::Simulate {
            scenario,
            area_cm2,
            init_pos_err_km,
            dwell_sec,
            n_dwells,
            outliers,
            output,
        } => {
            let sc = MissionScenario::from_str_lenient(&scenario)?;
            let mut cfg = SimConfig::for_scenario(sc);
            if let Some(a) = area_cm2 {
                cfg.detector_area_cm2 = a;
            }
            if let Some(p) = init_pos_err_km {
                cfg.init_pos_err_km = p;
            }
            if let Some(d) = dwell_sec {
                cfg.dwell_sec = d;
            }
            if let Some(n) = n_dwells {
                cfg.n_dwells = n;
            }
            if let Some(o) = outliers {
                cfg.inject_outliers = o;
            }
            let rep = run_deep_space_simulation(&cfg)?;
            if let Some(out_p) = &output {
                std::fs::write(out_p, serde_json::to_string_pretty(&rep)?)?;
            }
            if cli.json {
                println!("{}", serde_json::to_string_pretty(&rep)?);
            } else {
                let s = &rep.solution;
                println!(
                    "=== XNAV-India Deep-Space Simulation: {} ===",
                    rep.scenario_name
                );
                println!(
                    "  DSN 1-Way Light Time : {:.2} s | Constellation 4D GDOP: {:.2} ({})",
                    rep.dsn_one_way_light_time_s,
                    rep.constellation_gdop.gdop_4d.unwrap_or(0.0),
                    rep.constellation_gdop.rating
                );
                println!(
                    "  Initial Blind Error  : {:.1} km pos / {:.1} m/s vel",
                    s.init_pos_err_km.unwrap_or(0.0),
                    s.init_vel_err_ms.unwrap_or(0.0)
                );
                println!(
                    "  Converged 3D Error   : Final = {:.2} km | Min = {:.2} km | RMS = {:.2} km",
                    s.final_3d_km.unwrap_or(0.0),
                    s.min_3d_km.unwrap_or(0.0),
                    s.rms_3d_km.unwrap_or(0.0)
                );
                println!(
                    "  Velocity / Timing    : Vel RMS = {:.3} m/s | Post-fit TOA = {:.2} µs | Outliers Rejected = {}/{}",
                    s.rms_vel_ms.unwrap_or(0.0),
                    s.post_fit_toa_rms_us,
                    s.n_outliers_rejected,
                    cfg.inject_outliers
                );
                let t_final_s = s.epochs.last().map(|e| e.t_s).unwrap_or(0.0);
                let true_final_bias_us =
                    cfg.true_clock_bias_us + cfg.true_clock_drift_ppb * 1e-3 * t_final_s;
                if s.ambiguity_candidates_tested > 0 {
                    println!(
                        "  Stage-0 Cycle Lock   : {} integer lattice hypotheses tested | Post-Acq 3D = {:.2} km (true wrapped MSPs)",
                        s.ambiguity_candidates_tested,
                        s.post_acquisition_3d_km.unwrap_or(0.0)
                    );
                }
                println!(
                    "  Recovered Clock      : Final Bias = {:.1} µs (true {:.1} µs, Δ = {:.1} µs) | Drift = {:.2} ppb (true {:.2} ppb)",
                    s.final_clock_bias_us,
                    true_final_bias_us,
                    (s.final_clock_bias_us - true_final_bias_us).abs(),
                    s.final_clock_drift_ppb,
                    cfg.true_clock_drift_ppb
                );
            }
        }

        Command::MonteCarlo {
            scenario,
            trials,
            area_cm2,
            init_pos_err_km,
            outliers,
            output,
        } => {
            let sc = MissionScenario::from_str_lenient(&scenario)?;
            let mut cfg = SimConfig::for_scenario(sc);
            if let Some(a) = area_cm2 {
                cfg.detector_area_cm2 = a;
            }
            if let Some(p) = init_pos_err_km {
                cfg.init_pos_err_km = p;
            }
            if let Some(o) = outliers {
                cfg.inject_outliers = o;
            }
            let rep = run_monte_carlo_simulation(&cfg, trials)?;
            if let Some(out_p) = &output {
                std::fs::write(out_p, serde_json::to_string_pretty(&rep)?)?;
            }
            if cli.json {
                println!("{}", serde_json::to_string_pretty(&rep)?);
            } else {
                println!(
                    "=== XNAV-India {}-Seed Randomized 3D Monte Carlo: {} ===",
                    rep.n_trials, rep.scenario_name
                );
                println!(
                    "  Blind 3D Init (Rand) : {:.0} km | Detector: {:.0} cm² | True Wrapped MSPs (1.56–151.6 ms)",
                    rep.init_pos_err_km, rep.detector_area_cm2
                );
                println!(
                    "  Cycle-Lock Rate      : {:.1}% (<100 km) | Sub-30 km Rate: {:.1}%",
                    rep.cycle_lock_rate_pct, rep.sub_30km_rate_pct
                );
                println!(
                    "  Stage-0 Post-Acq 3D  : Median = {:.2} km",
                    rep.median_post_acq_km
                );
                println!(
                    "  Final 3D Error       : Median = {:.2} km | P90 = {:.2} km | P95 = {:.2} km | Max = {:.2} km",
                    rep.median_final_3d_km,
                    rep.p90_final_3d_km,
                    rep.p95_final_3d_km,
                    rep.max_final_3d_km
                );
                println!(
                    "  Best 3D / Vel / Clk  : Med Min3D = {:.2} km | Med Vel = {:.2} m/s | Med Clk Δ = {:.1} µs",
                    rep.median_min_3d_km, rep.median_vel_rms_ms, rep.median_clock_err_us
                );
                println!(
                    "  15σ Spike Gating     : {}/{} rejected across {} trials",
                    rep.total_outliers_rejected, rep.total_outliers_injected, rep.n_trials
                );
            }
        }

        Command::Solve {
            input,
            ephem,
            truth_orb,
            caldb,
            pulsar,
            par,
            emin,
            emax,
            slice_sec,
            min_photons,
            init_pos_err_km,
            init_vel_err_ms,
            init_clock_bias_us,
            photon_mle,
            no_refold,
            strict_blind,
            init_state,
            output,
        } => {
            // If `--input` is a raw LAXPC Level-1 directory, reduce it in-process first!
            let _temp_dir;
            let (event_fits, effective_truth_orb) = if input.is_dir() {
                let td = tempfile::tempdir()?;
                eprintln!(
                    "Reducing raw AstroSat LAXPC Level-1 directory {} via astrosat-laxpc...",
                    input.display()
                );
                let (evn, orb) = reduce_raw_laxpc_l1(&input, td.path(), caldb.as_deref())?;
                _temp_dir = Some(td);
                (evn, truth_orb.or(Some(orb)))
            } else {
                _temp_dir = None;
                (input, truth_orb)
            };

            let psr = if let Some(par_path) = par {
                parse_tempo2_par(par_path)?
            } else {
                find_builtin_pulsar(&pulsar).ok_or_else(|| {
                    anyhow::anyhow!("unknown pulsar '{pulsar}'; run `xnav catalog`")
                })?
            };

            let energy_kev = match (emin, emax) {
                (Some(a), Some(b)) if b > a => Some((a, b)),
                (Some(_), Some(_)) => bail!("--emax must be greater than --emin"),
                (Some(a), None) => Some((a, 500.0)),
                (None, Some(b)) => Some((0.0, b)),
                (None, None) => None,
            };

            let solver_cfg = SolverConfig {
                dynamics: DynamicsModel::EarthJ2J4,
                prior_pos_sigma_km: (init_pos_err_km * 2.5).max(400.0),
                prior_vel_sigma_ms: (init_vel_err_ms * 3.0).max(150.0),
                ..SolverConfig::default()
            };

            let explicit_initial_state = if let Some(raw_s) = init_state {
                let vals: Vec<f64> = raw_s
                    .split(',')
                    .map(|s| s.trim().parse::<f64>())
                    .collect::<std::result::Result<_, _>>()
                    .map_err(|e| anyhow::anyhow!("invalid --init-state float: {e}"))?;
                if vals.len() != 6 {
                    bail!("--init-state requires 6 comma-separated values: x_km,y_km,z_km,vx_kms,vy_kms,vz_kms");
                }
                Some([
                    vals[0] * 1000.0,
                    vals[1] * 1000.0,
                    vals[2] * 1000.0,
                    vals[3] * 1000.0,
                    vals[4] * 1000.0,
                    vals[5] * 1000.0,
                    init_clock_bias_us * 1e-6,
                    0.0,
                ])
            } else {
                None
            };

            let req = FlightXnavRequest {
                event_fits,
                ephem_path: ephem,
                truth_orb: effective_truth_orb,
                pulsar: psr,
                energy_kev,
                toa_config: ToaConfig {
                    slice_sec,
                    min_photons,
                    use_photon_mle: photon_mle,
                    ..ToaConfig::default()
                },
                solver_config: solver_cfg,
                init_pos_err_km,
                init_vel_err_ms,
                init_clock_bias_us,
                explicit_initial_state,
                orbit_aided_refold: !no_refold,
                generate_waterfalls: output.is_some(),
                strict_blind_template: strict_blind,
            };

            let rep = run_real_flight_xnav(&req)?;
            if let Some(out_p) = &output {
                std::fs::write(out_p, serde_json::to_string_pretty(&rep)?)?;
            }
            if cli.json {
                println!("{}", serde_json::to_string_pretty(&rep)?);
            } else {
                let s = &rep.solution;
                println!("=== XNAV-India Real AstroSat Flight Telemetry Navigation ===");
                println!(
                    "  Instrument / Target  : {} | {} (ObsID: {}) | {} photons ({:.1} s span)",
                    rep.ingest.instrument,
                    rep.pulsar.name,
                    rep.ingest.obs_id,
                    rep.ingest.n_events,
                    rep.ingest.span_s
                );
                println!(
                    "  Ephemeris / Elapsed  : {} | Solved in {:.2} s (Stage A: {} iters, Stage B: {} iters)",
                    rep.ephemeris_backend,
                    rep.elapsed_ms as f64 / 1000.0,
                    s.stage_a_iters,
                    s.stage_b_iters
                );
                println!(
                    "  Pulsar Signal        : f0 = {:.10} Hz (P = {:.6} ms) | Z²_8 = {:.1} | Roemer S-wave = ±{:.2} ms",
                    rep.refined_f0_hz,
                    1000.0 / rep.refined_f0_hz,
                    rep.refined_z2,
                    s.roemer_amplitude_ms
                );
                if let (Some(rus), Some(rkm)) = (rep.raw_toa_rms_us, rep.raw_toa_rms_km) {
                    println!(
                        "  Raw Photon TOA RMS   : {:.1} µs ({:.2} km LOS) vs withheld ISRO orbit",
                        rus, rkm
                    );
                }
                println!(
                    "  Post-Fit TOA RMS     : {:.1} µs (Median photon CRLB = {:.1} µs | {} slices, {} outliers gated)",
                    s.post_fit_toa_rms_us, s.median_crlb_us, s.n_measurements, s.n_outliers_rejected
                );
                if let Some(i_km) = s.init_pos_err_km {
                    println!(
                        "  Orbit Convergence    : {:.1} km / {:.1} m/s -> 3D RMS = {:.2} km (Final = {:.2} km, Min = {:.2} km)",
                        i_km,
                        s.init_vel_err_ms.unwrap_or(0.0),
                        s.rms_3d_km.unwrap_or(0.0),
                        s.final_3d_km.unwrap_or(0.0),
                        s.min_3d_km.unwrap_or(0.0)
                    );
                    println!(
                        "  Component Breakdown  : Radial = {:.2} km | LOS = {:.2} km | Along-Track = {:.2} km | Vel = {:.2} m/s",
                        s.rms_radial_km.unwrap_or(0.0),
                        s.rms_los_km.unwrap_or(0.0),
                        s.rms_along_track_km.unwrap_or(0.0),
                        s.rms_vel_ms.unwrap_or(0.0)
                    );
                }
                println!(
                    "  Osculating Elements  : a = {:.1} km (alt {:.1} km), e = {:.5}, i = {:.2}°, T = {:.2} min",
                    s.final_keplerian.semi_major_axis_km,
                    s.final_keplerian.altitude_km,
                    s.final_keplerian.eccentricity,
                    s.final_keplerian.inclination_deg,
                    s.final_keplerian.period_min
                );
            }
        }

        Command::Ui {
            host,
            port,
            data_root,
        } => {
            xnav_ui::serve_blocking(&host, port, data_root)?;
        }
    }
    Ok(())
}
