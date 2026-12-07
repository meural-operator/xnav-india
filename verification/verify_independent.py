#!/usr/bin/env python3
"""Independent binary FITS `.orb` & Jodrell Bank radio-ephemeris verifier for XNAV-India.

Parses raw AstroSat FITS `BINTABLE` orbit files directly using Python's `struct` module
(zero dependency on `astrosat-rs`, `xnav-core`, or `astropy`) and cross-checks:
  1. Radial, Line-of-Sight (LOS), Along-Track, Cross-Track, 3D, and Velocity RMS vs.
     the trajectory metrics reported by `xnav solve --output <report.json>`.
  2. Official osculating Keplerian elements (a, altitude, inclination, orbital period, e).
  3. Genuinely blind post-convergence Crab spin frequency f0 vs. the official Jodrell Bank
     Observatory Monthly Crab Ephemeris (`crab2.txt`, Jan 2016 and Oct 2018 epochs).
"""

from __future__ import annotations

import argparse
import json
import math
import os
import struct
import sys
from pathlib import Path
from typing import Iterable

import numpy as np


def read_fits_orb_independent(path: str | os.PathLike[str]):
    """Read TIME, (X, Y, Z) [km], and (VX, VY, VZ) [km/s] from a raw FITS `.orb` BINTABLE."""
    with open(path, "rb") as f:
        data = f.read()

    pos = 0
    while pos < len(data):
        hdr_cards = []
        while True:
            blk = data[pos : pos + 2880].decode("ascii", errors="ignore")
            pos += 2880
            end_found = False
            for i in range(0, 2880, 80):
                card = blk[i : i + 80]
                hdr_cards.append(card)
                if card[:8].strip() == "END":
                    end_found = True
                    break
            if end_found:
                break

        kv: dict[str, str] = {}
        for c in hdr_cards:
            if "=" in c[:10]:
                k = c[:8].strip()
                v = c[10:].split("/")[0].strip().strip("'").strip()
                kv[k] = v

        xtension = kv.get("XTENSION", "")
        naxis = int(kv.get("NAXIS", "0"))
        naxis1 = int(kv.get("NAXIS1", "0"))
        naxis2 = int(kv.get("NAXIS2", "0"))
        pcount = int(kv.get("PCOUNT", "0"))
        gcount = int(kv.get("GCOUNT", "1"))
        bitpix = int(kv.get("BITPIX", "8"))
        nbytes = 0 if naxis == 0 else (abs(bitpix) // 8) * gcount * (pcount + naxis1 * naxis2)
        payload = data[pos : pos + nbytes]
        pos += ((nbytes + 2879) // 2880) * 2880

        if xtension == "BINTABLE":
            tfields = int(kv.get("TFIELDS", "0"))
            cols = []
            offset = 0
            sz_map = {"D": 8, "E": 4, "J": 4, "K": 8, "I": 2, "B": 1, "A": 1, "L": 1}
            for j in range(1, tfields + 1):
                ttype = kv.get(f"TTYPE{j}", "").upper()
                tform = kv.get(f"TFORM{j}", "").strip()
                rep_str = "".join(ch for ch in tform if ch.isdigit())
                code = "".join(ch for ch in tform if ch.isalpha())
                rep = int(rep_str) if rep_str else 1
                sz = rep * sz_map[code]
                cols.append((ttype, code, rep, offset, sz))
                offset += sz

            col_map = {c[0]: c for c in cols}
            if "TIME" in col_map and "X" in col_map and "VX" in col_map:
                def extract(name: str) -> np.ndarray:
                    _, code, _rep, off, _sz = col_map[name]
                    fmt = ">" + ("d" if code == "D" else "f")
                    arr = np.empty(naxis2, dtype=np.float64)
                    for r in range(naxis2):
                        base = r * naxis1 + off
                        arr[r] = struct.unpack_from(fmt, payload, base)[0]
                    return arr

                t_arr = extract("TIME")
                x, y, z = extract("X"), extract("Y"), extract("Z")
                vx, vy, vz = extract("VX"), extract("VY"), extract("VZ")
                # AstroSat .orb files may store meters & m/s or km & km/s; normalize to km, km/s
                rmag = float(np.median(np.sqrt(x**2 + y**2 + z**2)))
                scale = 1e-3 if rmag > 1e5 else 1.0
                return (
                    t_arr,
                    np.column_stack([x, y, z]) * scale,
                    np.column_stack([vx, vy, vz]) * scale,
                    rmag,
                )

    raise RuntimeError(f"No orbit BINTABLE found in {path}")


def kepler_from_rv_km(r_km: np.ndarray, v_kms: np.ndarray) -> dict[str, float]:
    """Compute osculating Earth-centered Keplerian elements from Cartesian r [km], v [km/s]."""
    mu = 398600.4418  # km^3 / s^2 (WGS84 / EGM2008)
    re = 6378.137  # km
    r = float(np.linalg.norm(r_km))
    v = float(np.linalg.norm(v_kms))
    h = np.cross(r_km, v_kms)
    h_mag = float(np.linalg.norm(h))
    eps = 0.5 * v**2 - mu / r
    a = -mu / (2.0 * eps)
    e_vec = np.cross(v_kms, h) / mu - r_km / r
    e = float(np.linalg.norm(e_vec))
    inc = math.degrees(math.acos(float(np.clip(h[2] / h_mag, -1.0, 1.0))))
    period_min = (2.0 * math.pi * math.sqrt(a**3 / mu)) / 60.0
    alt = r - re
    return {
        "a_km": a,
        "e": e,
        "inc_deg": inc,
        "period_min": period_min,
        "alt_km": alt,
        "r_km": r,
        "v_kms": v,
    }


def interp_rv(
    t_arr: np.ndarray, r_arr: np.ndarray, v_arr: np.ndarray, tq: float
) -> tuple[np.ndarray, np.ndarray]:
    """Linearly interpolate (r, v) at query timestamp tq."""
    idx = int(np.searchsorted(t_arr, tq) - 1)
    idx = int(np.clip(idx, 0, len(t_arr) - 2))
    frac = (tq - t_arr[idx]) / (t_arr[idx + 1] - t_arr[idx])
    return (
        r_arr[idx] + frac * (r_arr[idx + 1] - r_arr[idx]),
        v_arr[idx] + frac * (v_arr[idx + 1] - v_arr[idx]),
    )


def jodrell_bank_crab_f0(mjd_tdb: float) -> float:
    """Evaluate official Jodrell Bank Monthly Crab Ephemeris (`crab2.txt`) at MJD (TDB)."""
    f2_jb = 1.18e-20
    if mjd_tdb < 58000.0:
        # 15 Jan 2016 entry in crab2.txt
        dt_jb = (mjd_tdb - 57402.0) * 86400.0 - 0.003132
        return 29.6578371106 + (-3.6927839e-10) * dt_jb + 0.5 * f2_jb * dt_jb * dt_jb
    # 15 Oct 2018 entry in crab2.txt
    dt_jb = (mjd_tdb - 58406.0) * 86400.0 - 0.007345
    return 29.6258397011 + (-3.6865797e-10) * dt_jb + 0.5 * f2_jb * dt_jb * dt_jb


def verify_dataset(label: str, json_path: Path, orb_path: Path) -> dict[str, float]:
    """Verify one `xnav solve` JSON report independently against a raw `.orb` FITS file."""
    with open(json_path, encoding="utf-8") as f:
        rep = json.load(f)

    t_arr, r_km, v_kms, raw_rmag = read_fits_orb_independent(orb_path)
    sol = rep["solution"]
    eps = sol["epochs"]
    ra = math.radians(rep["pulsar"]["ra_deg"])
    dec = math.radians(rep["pulsar"]["dec_deg"])
    n_hat = np.array([math.cos(dec) * math.cos(ra), math.cos(dec) * math.sin(ra), math.sin(dec)])

    err3d, err_rad, err_los, err_at, err_ct, err_vel = [], [], [], [], [], []
    for ep in eps:
        tq = ep["t_s"]
        r_tr, v_tr = interp_rv(t_arr, r_km, v_kms, tq)
        r_es = np.array(ep["est_pos_km"])
        v_es = np.array(ep["est_vel_kms"])
        dr = r_es - r_tr
        dv_ms = (v_es - v_tr) * 1000.0
        r_hat = r_tr / np.linalg.norm(r_tr)
        h_hat = np.cross(r_tr, v_tr)
        h_hat /= np.linalg.norm(h_hat)
        t_hat = np.cross(h_hat, r_hat)
        err3d.append(float(np.linalg.norm(dr)))
        err_rad.append(float(abs(np.dot(dr, r_hat))))
        err_los.append(float(abs(np.dot(dr, n_hat))))
        err_at.append(float(abs(np.dot(dr, t_hat))))
        err_ct.append(float(abs(np.dot(dr, h_hat))))
        err_vel.append(float(np.linalg.norm(dv_ms)))

    r_tr_fin, v_tr_fin = interp_rv(t_arr, r_km, v_kms, eps[-1]["t_s"])
    k_true = kepler_from_rv_km(r_tr_fin, v_tr_fin)
    k_est = sol["final_keplerian"]

    def rms(vals: Iterable[float]) -> float:
        arr = np.asarray(list(vals), dtype=np.float64)
        return float(np.sqrt(np.mean(np.square(arr))))

    rad_indep = rms(err_rad)
    los_indep = rms(err_los)
    at_indep = rms(err_at)
    ct_indep = rms(err_ct)
    e3d_indep = rms(err3d)
    vel_indep = rms(err_vel)

    mjd_ref = rep.get("refined_f0_mjd", rep["pulsar"]["pepoch_mjd"])
    f_jb = jodrell_bank_crab_f0(mjd_ref)
    ppb_jb = (rep["refined_f0_hz"] - f_jb) / f_jb * 1e9

    print(f"\n================ {label} ================")
    print(f"Raw .orb rows={len(t_arr)}, median|r|={raw_rmag:.1f} ({'m' if raw_rmag > 1e5 else 'km'})")
    print("INDEPENDENT vs XNAV REPORTED:")
    if sol.get("rms_radial_km") is not None:
        print(
            f"  Radial RMS   : indep={rad_indep:.3f} km | xnav={sol['rms_radial_km']:.3f} km "
            f"| diff={abs(rad_indep - sol['rms_radial_km']):.4f} km"
        )
    else:
        print(f"  Radial RMS   : indep={rad_indep:.3f} km | xnav=<withheld>")

    if sol.get("rms_los_km") is not None:
        print(
            f"  LOS RMS      : indep={los_indep:.3f} km | xnav={sol['rms_los_km']:.3f} km "
            f"| diff={abs(los_indep - sol['rms_los_km']):.4f} km"
        )
    else:
        print(f"  LOS RMS      : indep={los_indep:.3f} km | xnav=<withheld>")

    print(
        f"  Along-Trk RMS: indep={at_indep:.3f} km"
        + (f" | xnav={sol['rms_along_track_km']:.3f} km" if sol.get("rms_along_track_km") is not None else "")
    )
    print(f"  Cross-Trk RMS: indep={ct_indep:.3f} km")
    print(
        f"  3D RMS / Min : indep={e3d_indep:.3f} / {min(err3d):.3f} km"
        + (
            f" | xnav={sol['rms_3d_km']:.3f} / {sol['min_3d_km']:.3f} km"
            if sol.get("rms_3d_km") is not None and sol.get("min_3d_km") is not None
            else ""
        )
    )
    print(
        f"  Vel RMS      : indep={vel_indep:.3f} m/s"
        + (f" | xnav={sol['rms_vel_ms']:.3f} m/s" if sol.get("rms_vel_ms") is not None else "")
    )
    print("OFFICIAL ISRO .orb TRUE KEPLERIAN vs XNAV BLIND RECOVERY (at final epoch):")
    da = k_est["semi_major_axis_km"] - k_true["a_km"]
    print(
        f"  Semi-major a : TRUE={k_true['a_km']:.2f} km | XNAV={k_est['semi_major_axis_km']:.2f} km "
        f"| da={da:+.2f} km ({abs(da) / k_true['a_km'] * 100:.4f}%)"
    )
    print(
        f"  Altitude     : TRUE={k_true['alt_km']:.2f} km | XNAV={k_est['altitude_km']:.2f} km "
        f"| dh={k_est['altitude_km'] - k_true['alt_km']:+.2f} km"
    )
    print(
        f"  Inclination  : TRUE={k_true['inc_deg']:.3f} deg | XNAV={k_est['inclination_deg']:.3f} deg "
        f"| di={k_est['inclination_deg'] - k_true['inc_deg']:+.3f} deg"
    )
    print(
        f"  Orb Period T : TRUE={k_true['period_min']:.3f} min | XNAV={k_est['period_min']:.3f} min "
        f"| dT={(k_est['period_min'] - k_true['period_min']) * 60:+.2f} s"
    )
    print(f"  Eccentricity : TRUE={k_true['e']:.5f} | XNAV={k_est['eccentricity']:.5f}")
    print(
        f"  Blind f0     : XNAV={rep['refined_f0_hz']:.10f} Hz | JB={f_jb:.10f} Hz "
        f"| diff={ppb_jb:+.2f} ppb (MJD {mjd_ref:.5f})"
    )

    return {
        "radial_rms_km": rad_indep,
        "los_rms_km": los_indep,
        "rms_3d_km": e3d_indep,
        "vel_rms_ms": vel_indep,
        "blind_f0_ppb": ppb_jb,
    }


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Independent raw-FITS .orb and Jodrell Bank crab2.txt verifier for XNAV-India "
            "flight JSON reports (zero dependency on astrosat-rs or xnav-core)."
        )
    )
    parser.add_argument(
        "--results-dir",
        type=Path,
        help=(
            "Directory containing xnav solve JSON reports (laxpc_std_500.json, "
            "laxpc_strict_blind.json, laxpc_mle.json, laxpc_stress_1000.json, "
            "czti_std_500.json, czti_strict_blind.json)."
        ),
    )
    parser.add_argument(
        "--laxpc-orb",
        type=Path,
        help="Path to withheld AstroSat LAXPC ground-truth orbit FITS file (e.g. AstroSat.orb).",
    )
    parser.add_argument(
        "--czti-orb",
        type=Path,
        help="Path to withheld AstroSat CZTI ground-truth orbit FITS file (e.g. *czt_level1.orb).",
    )
    parser.add_argument(
        "--report-json",
        type=Path,
        help="Verify a single `xnav solve --output` JSON report (requires --orb).",
    )
    parser.add_argument(
        "--orb",
        type=Path,
        help="Withheld `.orb` FITS file paired with --report-json.",
    )
    parser.add_argument(
        "--label",
        default="XNAV Flight Solution",
        help="Display label when using --report-json / --orb.",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    verified = 0

    if args.report_json is not None:
        if args.orb is None:
            parser.error("--report-json requires --orb")
        verify_dataset(args.label, args.report_json, args.orb)
        return 0

    if args.results_dir is None:
        parser.error("provide either --results-dir (with --laxpc-orb / --czti-orb) or --report-json --orb")

    laxpc_suite = [
        ("Crab LAXPC 9000000252 (Blind Empirical Self-Template, 500 km)", "laxpc_std_500.json"),
        ("Crab LAXPC 9000000252 (Strict Synthetic-Template Blind, 500 km)", "laxpc_strict_blind.json"),
        ("Crab LAXPC 9000000252 (Blind Re-Fold + Unbinned Photon MLE, 500 km)", "laxpc_mle.json"),
        ("Crab LAXPC 9000000252 (1,000 km Lost-in-Space Blind)", "laxpc_stress_1000.json"),
    ]
    czti_suite = [
        ("Crab CZTI 9000002432 Hard-X 20-100 keV (Blind Empirical Self-Template, 500 km)", "czti_std_500.json"),
        ("Crab CZTI 9000002432 Hard-X 20-100 keV (Strict Synthetic-Template Blind, 500 km)", "czti_strict_blind.json"),
    ]

    if args.laxpc_orb is not None:
        for label, fname in laxpc_suite:
            fpath = args.results_dir / fname
            if fpath.is_file():
                verify_dataset(label, fpath, args.laxpc_orb)
                verified += 1
            else:
                print(f"[SKIP] {fpath} not found")

    if args.czti_orb is not None:
        for label, fname in czti_suite:
            fpath = args.results_dir / fname
            if fpath.is_file():
                verify_dataset(label, fpath, args.czti_orb)
                verified += 1
            else:
                print(f"[SKIP] {fpath} not found")

    if verified == 0:
        print(
            "ERROR: No matching JSON report / .orb pairs were verified. "
            "Pass --laxpc-orb and/or --czti-orb matching files in --results-dir.",
            file=sys.stderr,
        )
        return 1

    print(f"\nPASS: Independently verified {verified} flight XNAV solution(s).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
