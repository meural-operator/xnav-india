# Security Policy

## Supported Versions

| Version | Supported |
| :--- | :--- |
| `0.1.x` | Yes |

## XNAV-India Mission Control (`xnav ui`) Security Model

`xnav ui` embeds a local HTTP server (`tiny_http`) designed for single-user loopback workflows (`127.0.0.1`, default port `8090`). Keep the following operational boundaries in mind:

- **Loopback Binding by Default**: `xnav ui` binds to `127.0.0.1` by default and serves embedded HTML/CSS/JS assets compiled directly into the binary (zero external CDN requests). Do not bind `--host 0.0.0.0` on untrusted networks without an authenticated reverse proxy or SSH tunnel (`ssh -L 8090:127.0.0.1:8090 ...`).
- **Bounded Request Payloads & Input Validation**: All `POST` API handlers enforce a 2 MB request body limit, validate numeric parameter bounds (`slice_sec`, `detector_area_cm2`, `dwell_sec`, `n_dwells`, `init_pos_err_km`), and catch panics per request without crashing the server.
- **Safe FITS Parsing**: AstroSat FITS ingestion delegates to `astrosat-fits` (pure-Rust memory-mapped parsing with checked arithmetic and zero `unsafe` C/CFITSIO FFI).

## Reporting a Vulnerability

Please report security vulnerabilities privately via [GitHub Security Advisories](https://github.com/meural-operator/xnav-india/security/advisories/new) rather than opening a public issue. Include reproduction steps, affected version, and minimal sample inputs where possible.
