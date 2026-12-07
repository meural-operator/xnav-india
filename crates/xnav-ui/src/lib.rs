//! `xnav-ui`: Zero-dependency embedded HTTP server & interactive Space-Flight Mission Control SPA
//! for XNAV-India (`tiny_http` + embedded HTML5/Canvas/SVG assets).

use std::io::Cursor;
use std::net::SocketAddr;
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::Arc;
use std::thread::{self, JoinHandle};
use std::time::Duration;

use anyhow::{anyhow, Result};
use serde::{Deserialize, Serialize};
use tiny_http::{Header, Method, Request, Response, Server, StatusCode};
use xnav_core::{
    builtin_catalog, compute_gdop, default_deep_space_constellation, find_builtin_pulsar,
    parse_tempo2_par, run_deep_space_simulation, run_real_flight_xnav, DynamicsModel,
    FlightXnavRequest, MissionScenario, SimConfig, SolverConfig, SwapTradePoint, ToaConfig,
};

const INDEX_HTML: &str = include_str!("../assets/index.html");
const STYLE_CSS: &str = include_str!("../assets/style.css");
const APP_JS: &str = include_str!("../assets/app.js");

const MAX_BODY_BYTES: usize = 2 * 1024 * 1024;

/// Auto-detected local AstroSat flight telemetry preset.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FlightPreset {
    pub id: String,
    pub label: String,
    pub instrument: String,
    pub pulsar_name: String,
    pub event_fits: String,
    pub truth_orb: String,
    pub ephem_path: Option<String>,
    pub emin_kev: Option<f64>,
    pub emax_kev: Option<f64>,
    pub slice_sec: f64,
    pub min_photons: usize,
    pub default_init_pos_km: f64,
    pub default_init_vel_ms: f64,
    pub available: bool,
    pub description: String,
}

#[derive(Debug, Clone, Serialize)]
struct HealthResponse {
    status: &'static str,
    version: &'static str,
    data_root: String,
    ephem_detected: Option<String>,
    presets: Vec<FlightPreset>,
}

#[derive(Debug, Deserialize)]
struct SolveApiRequest {
    pub event_fits: String,
    #[serde(default)]
    pub truth_orb: Option<String>,
    #[serde(default)]
    pub ephem_path: Option<String>,
    #[serde(default = "default_crab_pulsar")]
    pub pulsar: String,
    #[serde(default)]
    pub par_path: Option<String>,
    #[serde(default)]
    pub emin_kev: Option<f64>,
    #[serde(default)]
    pub emax_kev: Option<f64>,
    #[serde(default = "default_slice_sec")]
    pub slice_sec: f64,
    #[serde(default = "default_min_photons")]
    pub min_photons: usize,
    #[serde(default = "default_init_pos_km")]
    pub init_pos_err_km: f64,
    #[serde(default = "default_init_vel_ms")]
    pub init_vel_err_ms: f64,
    #[serde(default = "default_clock_bias_us")]
    pub init_clock_bias_us: f64,
    #[serde(default)]
    pub photon_mle: bool,
    #[serde(default = "default_true")]
    pub orbit_aided_refold: bool,
    #[serde(default)]
    pub strict_blind_template: bool,
}

fn default_crab_pulsar() -> String {
    "Crab Pulsar (Jan 2016)".to_string()
}
fn default_slice_sec() -> f64 {
    60.0
}
fn default_min_photons() -> usize {
    20_000
}
fn default_init_pos_km() -> f64 {
    500.0
}
fn default_init_vel_ms() -> f64 {
    50.0
}
fn default_clock_bias_us() -> f64 {
    400.0
}
fn default_true() -> bool {
    true
}

#[derive(Debug, Deserialize)]
struct SimulateApiRequest {
    #[serde(default = "default_mars")]
    pub scenario: String,
    #[serde(default)]
    pub detector_area_cm2: Option<f64>,
    #[serde(default)]
    pub dwell_sec: Option<f64>,
    #[serde(default)]
    pub n_dwells: Option<usize>,
    #[serde(default)]
    pub init_pos_err_km: Option<f64>,
    #[serde(default)]
    pub init_vel_err_ms: Option<f64>,
    #[serde(default)]
    pub inject_outliers: Option<usize>,
}

fn default_mars() -> String {
    "mars".to_string()
}

#[derive(Debug, Deserialize)]
struct GdopApiRequest {
    #[serde(default = "default_obs_sec")]
    pub obs_sec: f64,
    #[serde(default = "default_area")]
    pub area_cm2: f64,
    #[serde(default = "default_bkg")]
    pub background_ph_cm2_s: f64,
    #[serde(default)]
    pub pulsar_names: Option<Vec<String>>,
}

fn default_obs_sec() -> f64 {
    1800.0
}
fn default_area() -> f64 {
    1800.0
}
fn default_bkg() -> f64 {
    2.5e-4
}

#[derive(Debug, Serialize)]
struct GdopApiResponse {
    pub report: xnav_core::GdopReport,
    pub swap_curve: Vec<SwapTradePoint>,
}

/// Background-spawnable server handle (for integration tests & embedded launches).
pub struct XnavUiServer {
    pub addr: SocketAddr,
    shutdown: Arc<AtomicBool>,
    workers: Vec<JoinHandle<()>>,
}

impl XnavUiServer {
    pub fn spawn(host: &str, port: u16, data_root: PathBuf) -> Result<Self> {
        let bind = format!("{host}:{port}");
        let server = Arc::new(
            Server::http(&bind).map_err(|e| anyhow!("failed to bind xnav-ui on {bind}: {e}"))?,
        );
        let addr = server
            .server_addr()
            .to_ip()
            .ok_or_else(|| anyhow!("xnav-ui server did not bind to IP address"))?;
        let shutdown = Arc::new(AtomicBool::new(false));
        let root = Arc::new(data_root);

        let n_workers = 4usize;
        let mut workers = Vec::with_capacity(n_workers);
        for _ in 0..n_workers {
            let srv = Arc::clone(&server);
            let flag = Arc::clone(&shutdown);
            let dr = Arc::clone(&root);
            workers.push(thread::spawn(move || {
                while !flag.load(Ordering::Relaxed) {
                    match srv.recv_timeout(Duration::from_millis(120)) {
                        Ok(Some(req)) => handle_request(req, &dr),
                        Ok(None) => {}
                        Err(_) => break,
                    }
                }
            }));
        }

        Ok(Self {
            addr,
            shutdown,
            workers,
        })
    }

    pub fn stop(self) {
        self.shutdown.store(true, Ordering::Relaxed);
        for w in self.workers {
            let _ = w.join();
        }
    }
}

/// Launch the XNAV-India Mission Control dashboard and block until interrupted.
pub fn serve_blocking(host: &str, port: u16, data_root: PathBuf) -> Result<()> {
    let srv = XnavUiServer::spawn(host, port, data_root)?;
    eprintln!(
        "XNAV-India Mission Control listening at http://{}/",
        srv.addr
    );
    eprintln!("Press Ctrl+C to stop.");
    loop {
        thread::sleep(Duration::from_secs(3600));
    }
}

/// Auto-detect available AstroSat Crab flight datasets and JPL DE405 under `data_root`.
pub fn detect_presets(data_root: &Path) -> (Option<String>, Vec<FlightPreset>) {
    let ephem_cand = [
        data_root.join("ephem/JPLEPH.405"),
        data_root.join("data/ephem/JPLEPH.405"),
    ]
    .into_iter()
    .find(|p| p.is_file());
    let ephem_str = ephem_cand.map(|p| p.to_string_lossy().to_string());

    let lxp_evt = [
        data_root.join("crab_laxpc_9000000252/level2.event.fits"),
        data_root.join("laxpc/9000000252/level2.event.fits"),
    ]
    .into_iter()
    .find(|p| p.is_file())
    .unwrap_or_else(|| data_root.join("crab_laxpc_9000000252/level2.event.fits"));
    let lxp_orb = [
        data_root.join("crab_laxpc_9000000252/AstroSat.orb"),
        data_root.join("laxpc/9000000252/AstroSat.orb"),
    ]
    .into_iter()
    .find(|p| p.is_file())
    .unwrap_or_else(|| data_root.join("crab_laxpc_9000000252/AstroSat.orb"));

    let czt_evt = [
        data_root.join("sample/czti_2018/20181014_C04_007T02_9000002432_level2/czti/modeM0/AS1C04_007T02_9000002432cztM0_level2_quad_clean.evt"),
        data_root.join("crab_czti_9000002432/AS1C04_007T02_9000002432cztM0_level2_quad_clean.evt"),
    ]
    .into_iter()
    .find(|p| p.is_file())
    .unwrap_or_else(|| {
        data_root.join("sample/czti_2018/20181014_C04_007T02_9000002432_level2/czti/modeM0/AS1C04_007T02_9000002432cztM0_level2_quad_clean.evt")
    });
    let czt_orb = [
        data_root.join("sample/czti_2018/20181014_C04_007T02_9000002432_level2/czti/aux/aux1/AS1C04_007T02_9000002432czt_level1.orb"),
        data_root.join("crab_czti_9000002432/AS1C04_007T02_9000002432czt_level1.orb"),
    ]
    .into_iter()
    .find(|p| p.is_file())
    .unwrap_or_else(|| {
        data_root.join("sample/czti_2018/20181014_C04_007T02_9000002432_level2/czti/aux/aux1/AS1C04_007T02_9000002432czt_level1.orb")
    });

    let presets = vec![
        FlightPreset {
            id: "crab_laxpc_9000000252".to_string(),
            label: "AstroSat Crab LAXPC (9000000252 · Jan 2016 · 25.8M Photons)".to_string(),
            instrument: "LAXPC (LXP10/20/30)".to_string(),
            pulsar_name: "Crab Pulsar (Jan 2016)".to_string(),
            event_fits: lxp_evt.to_string_lossy().to_string(),
            truth_orb: lxp_orb.to_string_lossy().to_string(),
            ephem_path: ephem_str.clone(),
            emin_kev: None,
            emax_kev: None,
            slice_sec: 60.0,
            min_photons: 25_000,
            default_init_pos_km: 500.0,
            default_init_vel_ms: 50.0,
            available: lxp_evt.is_file() && lxp_orb.is_file(),
            description: "Real 3-unit AstroSat LAXPC Level-1→Level-2 Crab flight telemetry (1.25 orbits, 10 µs clock, 1.16 km radial accuracy with Photon MLE).".to_string(),
        },
        FlightPreset {
            id: "crab_czti_9000002432".to_string(),
            label: "AstroSat Crab CZTI Hard-X (9000002432 · Oct 2018 · 20–100 keV)".to_string(),
            instrument: "CZTI (Q0–Q3)".to_string(),
            pulsar_name: "Crab Pulsar (Oct 2018)".to_string(),
            event_fits: czt_evt.to_string_lossy().to_string(),
            truth_orb: czt_orb.to_string_lossy().to_string(),
            ephem_path: ephem_str.clone(),
            emin_kev: Some(20.0),
            emax_kev: Some(100.0),
            slice_sec: 180.0,
            min_photons: 8_000,
            default_init_pos_km: 500.0,
            default_init_vel_ms: 50.0,
            available: czt_evt.is_file() && czt_orb.is_file(),
            description: "Real AstroSat CZTI coded-mask hard X-ray Crab flight telemetry (1.89 orbits, official aux1/*.orb ground truth).".to_string(),
        },
    ];
    (ephem_str, presets)
}

fn handle_request(mut req: Request, data_root: &Path) {
    let url = req.url().split('?').next().unwrap_or("/").to_string();
    let method = req.method().clone();

    let result = catch_unwind(AssertUnwindSafe(|| match (method, url.as_str()) {
        (Method::Get, "/") | (Method::Get, "/index.html") => {
            send_static(req, INDEX_HTML, "text/html; charset=utf-8")
        }
        (Method::Get, "/style.css") => send_static(req, STYLE_CSS, "text/css; charset=utf-8"),
        (Method::Get, "/app.js") => {
            send_static(req, APP_JS, "application/javascript; charset=utf-8")
        }
        (Method::Get, "/api/health") => {
            let (ephem, presets) = detect_presets(data_root);
            let payload = HealthResponse {
                status: "ok",
                version: env!("CARGO_PKG_VERSION"),
                data_root: data_root.to_string_lossy().to_string(),
                ephem_detected: ephem,
                presets,
            };
            send_json(req, 200, &payload)
        }
        (Method::Get, "/api/catalog") => send_json(req, 200, &builtin_catalog()),
        (Method::Post, "/api/solve") => match read_json::<SolveApiRequest>(&mut req) {
            Ok(body) => match execute_solve(body) {
                Ok(rep) => send_json(req, 200, &rep),
                Err((code, msg)) => send_error(req, code, &msg),
            },
            Err(e) => send_error(req, 400, &e),
        },
        (Method::Post, "/api/simulate") => match read_json::<SimulateApiRequest>(&mut req) {
            Ok(body) => match execute_simulate(body) {
                Ok(rep) => send_json(req, 200, &rep),
                Err((code, msg)) => send_error(req, code, &msg),
            },
            Err(e) => send_error(req, 400, &e),
        },
        (Method::Post, "/api/gdop") => match read_json::<GdopApiRequest>(&mut req) {
            Ok(body) => match execute_gdop(body) {
                Ok(rep) => send_json(req, 200, &rep),
                Err((code, msg)) => send_error(req, code, &msg),
            },
            Err(e) => send_error(req, 400, &e),
        },
        _ => send_error(req, 404, "not found"),
    }));

    if result.is_err() {
        tracing::error!("panic while handling request to {url}");
    }
}

fn execute_solve(
    body: SolveApiRequest,
) -> std::result::Result<xnav_core::FlightXnavReport, (u16, String)> {
    let evt_path = PathBuf::from(body.event_fits.trim());
    if !evt_path.is_file() {
        return Err((
            400,
            format!("event FITS file not found: {}", evt_path.display()),
        ));
    }
    if !(15.0..=1800.0).contains(&body.slice_sec) {
        return Err((400, "slice_sec must be between 15 and 1800 seconds".into()));
    }
    if !(0.0..=5000.0).contains(&body.init_pos_err_km) {
        return Err((400, "init_pos_err_km must be between 0 and 5000 km".into()));
    }
    let energy_kev = match (body.emin_kev, body.emax_kev) {
        (Some(a), Some(b)) if b > a => Some((a, b)),
        (Some(_), Some(_)) => {
            return Err((
                400,
                "emax_kev must be strictly greater than emin_kev".into(),
            ))
        }
        (Some(a), None) => Some((a, 500.0)),
        (None, Some(b)) => Some((0.0, b)),
        (None, None) => None,
    };

    let pulsar = if let Some(pp) = body.par_path.filter(|s| !s.trim().is_empty()) {
        parse_tempo2_par(pp).map_err(|e| (400, e.to_string()))?
    } else {
        find_builtin_pulsar(&body.pulsar)
            .ok_or_else(|| (400, format!("unknown pulsar '{}'", body.pulsar)))?
    };

    let ephem_path = body
        .ephem_path
        .filter(|s| !s.trim().is_empty())
        .map(PathBuf::from)
        .filter(|p| p.is_file());
    let truth_orb = body
        .truth_orb
        .filter(|s| !s.trim().is_empty())
        .map(PathBuf::from);
    if let Some(ref orb) = truth_orb {
        if !orb.is_file() {
            return Err((
                400,
                format!("truth orbit file not found: {}", orb.display()),
            ));
        }
    }

    let solver_cfg = SolverConfig {
        dynamics: DynamicsModel::EarthJ2J4,
        prior_pos_sigma_km: (body.init_pos_err_km * 2.5).max(400.0),
        prior_vel_sigma_ms: (body.init_vel_err_ms * 3.0).max(150.0),
        ..SolverConfig::default()
    };

    let req = FlightXnavRequest {
        event_fits: evt_path,
        ephem_path,
        truth_orb,
        pulsar,
        energy_kev,
        toa_config: ToaConfig {
            slice_sec: body.slice_sec,
            min_photons: body.min_photons.max(500),
            use_photon_mle: body.photon_mle,
            ..ToaConfig::default()
        },
        solver_config: solver_cfg,
        init_pos_err_km: body.init_pos_err_km,
        init_vel_err_ms: body.init_vel_err_ms,
        init_clock_bias_us: body.init_clock_bias_us,
        explicit_initial_state: None,
        orbit_aided_refold: body.orbit_aided_refold,
        generate_waterfalls: true,
        strict_blind_template: body.strict_blind_template,
    };

    run_real_flight_xnav(&req).map_err(|e| (422, e.to_string()))
}

fn execute_simulate(
    body: SimulateApiRequest,
) -> std::result::Result<xnav_core::DeepSpaceSimReport, (u16, String)> {
    let sc = MissionScenario::from_str_lenient(&body.scenario).map_err(|e| (400, e.to_string()))?;
    let mut cfg = SimConfig::for_scenario(sc);
    if let Some(a) = body.detector_area_cm2 {
        if !(20.0..=50_000.0).contains(&a) {
            return Err((400, "detector_area_cm2 must be in 20..=50000".into()));
        }
        cfg.detector_area_cm2 = a;
    }
    if let Some(d) = body.dwell_sec {
        if !(30.0..=20_000.0).contains(&d) {
            return Err((400, "dwell_sec must be in 30..=20000".into()));
        }
        cfg.dwell_sec = d;
    }
    if let Some(n) = body.n_dwells {
        if !(8..=200).contains(&n) {
            return Err((400, "n_dwells must be in 8..=200".into()));
        }
        cfg.n_dwells = n;
    }
    if let Some(p) = body.init_pos_err_km {
        if !(0.0..=10_000.0).contains(&p) {
            return Err((400, "init_pos_err_km must be in 0..=10000".into()));
        }
        cfg.init_pos_err_km = p;
    }
    if let Some(v) = body.init_vel_err_ms {
        cfg.init_vel_err_ms = v.clamp(0.0, 500.0);
    }
    if let Some(o) = body.inject_outliers {
        cfg.inject_outliers = o.min(10);
    }

    run_deep_space_simulation(&cfg).map_err(|e| (422, e.to_string()))
}

fn execute_gdop(body: GdopApiRequest) -> std::result::Result<GdopApiResponse, (u16, String)> {
    let pulsars = if let Some(names) = body.pulsar_names {
        let mut selected = Vec::new();
        for name in names {
            if let Some(p) = find_builtin_pulsar(&name) {
                selected.push(p);
            }
        }
        if selected.is_empty() {
            return Err((400, "no recognized pulsar names in selection".into()));
        }
        selected
    } else {
        default_deep_space_constellation()
    };

    let report = compute_gdop(
        &pulsars,
        body.obs_sec,
        body.area_cm2,
        body.background_ph_cm2_s,
    )
    .map_err(|e| (400, e.to_string()))?;

    let swap_specs = [
        (100.0, "6U CubeSat (100 cm²)"),
        (300.0, "MicroSat SDD (300 cm²)"),
        (976.0, "AstroSat CZTI (976 cm²)"),
        (1800.0, "NICER / SEXTANT (1,800 cm²)"),
        (6000.0, "AstroSat LAXPC (6,000 cm²)"),
    ];
    let mut swap_curve = Vec::with_capacity(swap_specs.len());
    for (area, lbl) in swap_specs {
        let g = compute_gdop(&pulsars, body.obs_sec, area, body.background_ph_cm2_s)
            .map_err(|e| (400, e.to_string()))?;
        swap_curve.push(SwapTradePoint {
            detector_area_cm2: area,
            label: lbl.to_string(),
            crlb_3d_unknown_clock_km: g.crlb_3d_unknown_clock_km.unwrap_or(0.0),
            crlb_3d_known_clock_km: g.crlb_3d_known_clock_km.unwrap_or(0.0),
        });
    }

    Ok(GdopApiResponse { report, swap_curve })
}

fn read_json<T: for<'de> Deserialize<'de>>(req: &mut Request) -> std::result::Result<T, String> {
    if let Some(len) = req.body_length() {
        if len > MAX_BODY_BYTES {
            return Err("request body exceeds 2 MB limit".into());
        }
    }
    let mut buf = String::new();
    req.as_reader()
        .read_to_string(&mut buf)
        .map_err(|e| format!("failed reading request body: {e}"))?;
    if buf.len() > MAX_BODY_BYTES {
        return Err("request body exceeds 2 MB limit".into());
    }
    serde_json::from_str(&buf).map_err(|e| format!("invalid JSON payload: {e}"))
}

fn send_static(req: Request, body: &str, content_type: &str) {
    let mut resp = Response::from_string(body);
    if let Ok(h) = Header::from_bytes(&b"Content-Type"[..], content_type.as_bytes()) {
        resp = resp.with_header(h);
    }
    let _ = req.respond(resp);
}

fn send_json<T: Serialize>(req: Request, status: u16, payload: &T) {
    match serde_json::to_string(payload) {
        Ok(s) => {
            let resp = Response::new(
                StatusCode(status),
                vec![Header::from_bytes(
                    &b"Content-Type"[..],
                    &b"application/json; charset=utf-8"[..],
                )
                .unwrap()],
                Cursor::new(s.into_bytes()),
                None,
                None,
            );
            let _ = req.respond(resp);
        }
        Err(e) => send_error(req, 500, &format!("JSON serialization error: {e}")),
    }
}

fn send_error(req: Request, status: u16, message: &str) {
    let body = serde_json::json!({ "error": message }).to_string();
    let resp = Response::new(
        StatusCode(status),
        vec![Header::from_bytes(
            &b"Content-Type"[..],
            &b"application/json; charset=utf-8"[..],
        )
        .unwrap()],
        Cursor::new(body.into_bytes()),
        None,
        None,
    );
    let _ = req.respond(resp);
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{Read, Write};
    use std::net::TcpStream;

    fn http_req(addr: SocketAddr, method: &str, path: &str, body: Option<&str>) -> (u16, String) {
        let mut stream = TcpStream::connect(addr).expect("connect");
        let payload = body.unwrap_or("");
        let raw = format!(
            "{method} {path} HTTP/1.1\r\nHost: localhost\r\nContent-Type: application/json\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{payload}",
            payload.len()
        );
        stream.write_all(raw.as_bytes()).expect("write");
        let mut resp = String::new();
        stream.read_to_string(&mut resp).expect("read");
        let code: u16 = resp
            .lines()
            .next()
            .and_then(|l| l.split_whitespace().nth(1))
            .and_then(|s| s.parse().ok())
            .unwrap_or(0);
        let body_part = resp.split("\r\n\r\n").nth(1).unwrap_or("").to_string();
        (code, body_part)
    }

    #[test]
    fn ui_server_health_simulate_gdop_and_error_edges() {
        let srv = XnavUiServer::spawn("127.0.0.1", 0, std::env::temp_dir()).expect("spawn");
        let addr = srv.addr;

        let (code_html, html) = http_req(addr, "GET", "/", None);
        assert_eq!(code_html, 200);
        assert!(html.contains("XNAV-INDIA"));

        let (code_h, h_body) = http_req(addr, "GET", "/api/health", None);
        assert_eq!(code_h, 200);
        assert!(h_body.contains("\"status\":\"ok\""));

        let (code_sim, sim_body) = http_req(
            addr,
            "POST",
            "/api/simulate",
            Some(r#"{"scenario":"mars","init_pos_err_km":2000}"#),
        );
        assert_eq!(code_sim, 200, "sim failed: {sim_body}");
        assert!(sim_body.contains("Mangalyaan Mars"));

        let (code_gdop, gdop_body) = http_req(
            addr,
            "POST",
            "/api/gdop",
            Some(r#"{"obs_sec":1800,"area_cm2":1800}"#),
        );
        assert_eq!(code_gdop, 200, "gdop failed: {gdop_body}");
        assert!(gdop_body.contains("swap_curve"));

        // Edge case: missing file should return clean 400 JSON error, not panic!
        let (code_err, err_body) = http_req(
            addr,
            "POST",
            "/api/solve",
            Some(r#"{"event_fits":"/nonexistent/fake.fits"}"#),
        );
        assert_eq!(code_err, 400);
        assert!(err_body.contains("not found"));

        // Edge case: invalid scenario returns 400
        let (code_bad_sc, _) = http_req(
            addr,
            "POST",
            "/api/simulate",
            Some(r#"{"scenario":"pluto_express"}"#),
        );
        assert_eq!(code_bad_sc, 400);

        srv.stop();
    }
}
