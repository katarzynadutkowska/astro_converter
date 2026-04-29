#!/usr/bin/env python3
"""Astro conversion tools for angular sizes, distances, redshift, and wavelength.

Run a browser interface:
    python astro_converter.py web

Run from the terminal:
    python astro_converter.py convert --mode angular-to-linear --size 1 --size-unit arcsec --distance 1 --distance-unit z
"""

from __future__ import annotations

import argparse
import errno
import json
import math
import sys
import webbrowser
from dataclasses import dataclass
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from typing import Any
from urllib.parse import parse_qs, urlparse


PI = math.pi
C_LIGHT = 299_792_458.0
YEAR_S = 365.25 * 24 * 3600
PC_M = 30_856_775_814_671_900.0
AU_M = 149_597_870_700.0
LYR_M = YEAR_S * C_LIGHT
FT_M = 0.3048
MI_M = 5280.0 * FT_M
YD_M = 0.9144
HUBBLE_100_M_S_MPC = 100_000.0

NEFF = 3.046
T_CMB_0 = 2.7255
RHOCRIT = 1.46878541e6
OMEGA_R_H2_PHOTONS = (PI * PI / 15.0) * (T_CMB_0**4) / RHOCRIT
OMEGA_R_H2 = OMEGA_R_H2_PHOTONS * (1.0 + NEFF * (7.0 / 8.0) * ((4.0 / 11.0) ** (4.0 / 3.0)))

ANGLE_UNITS = ("arcdeg", "arcmin", "arcsec", "rad")
LENGTH_UNITS = ("m", "km", "pc", "kpc", "Mpc", "au", "lyr", "lGyr", "ft", "mi", "yd")
LINEAR_UNITS = ("m", "km", "pc", "kpc", "Mpc", "au", "ft", "mi", "yd")
DISTANCE_UNITS = ("z", "a", *LENGTH_UNITS)
METHODS = ("general", "Trigo")
FREQUENCY_UNITS = ("Hz", "kHz", "MHz", "GHz", "THz")
WAVELENGTH_UNITS = ("m", "cm", "mm", "um", "nm", "angstrom")

MODEL_PRESETS: dict[str, tuple[float, float, float]] = {
    "planck2018BAO": (0.6766, 0.3111, 0.6889),
    "planck2018": (0.6736, 0.3153, 0.6847),
    "planck2016": (0.6731, 0.3150, 0.6850),
    "wmap9": (0.7120, 0.2640, 0.7360),
    "custom": (0.7000, 0.3000, 0.7000),
}


class ConversionError(ValueError):
    """Raised for invalid physical inputs or unsupported options."""


@dataclass(frozen=True)
class Cosmology:
    h: float = MODEL_PRESETS["planck2018BAO"][0]
    omega_m: float = MODEL_PRESETS["planck2018BAO"][1]
    omega_l: float = MODEL_PRESETS["planck2018BAO"][2]

    @property
    def omega_r(self) -> float:
        return OMEGA_R_H2 / (self.h * self.h)

    @property
    def omega_k(self) -> float:
        return 1.0 - self.omega_m - self.omega_l - self.omega_r

    @property
    def hubble_time_gyr(self) -> float:
        return ((1e6 / 1e9) * (PC_M / YEAR_S)) / (HUBBLE_100_M_S_MPC * self.h)

    @classmethod
    def from_model(cls, model: str, h: float | None = None, omega_m: float | None = None, omega_l: float | None = None) -> "Cosmology":
        base = MODEL_PRESETS.get(model)
        if base is None:
            raise ConversionError(f"Unknown cosmology model: {model}")
        return cls(h if h is not None else base[0], omega_m if omega_m is not None else base[1], omega_l if omega_l is not None else base[2])

    def validate(self) -> None:
        if self.h <= 0:
            raise ConversionError("Hubble parameter h must be greater than zero.")
        if self.omega_m < 0 or self.omega_l < 0:
            raise ConversionError("Omega_M and Omega_L must be non-negative.")


def _simpson_integral(start: float, end: float, fn, intervals: int = 4096) -> float:
    if end <= start:
        return 0.0
    if intervals % 2:
        intervals += 1
    h = (end - start) / intervals
    total = fn(start) + fn(end)
    for i in range(1, intervals):
        total += (4 if i % 2 else 2) * fn(start + i * h)
    return total * h / 3.0


def _adot(a: float, cosmo: Cosmology) -> float:
    return math.sqrt((cosmo.omega_r / (a * a)) + (cosmo.omega_m / a) + cosmo.omega_k + (cosmo.omega_l * a * a))


def z_to_light_travel_gly(z: float, cosmo: Cosmology) -> float:
    _validate_z(z)
    atime = 1.0 / (1.0 + z)
    integral = _simpson_integral(atime, 1.0, lambda a: 1.0 / _adot(a, cosmo))
    return cosmo.hubble_time_gyr * integral


def z_to_comoving_now_gly(z: float, cosmo: Cosmology) -> float:
    _validate_z(z)
    atime = 1.0 / (1.0 + z)
    integral = _simpson_integral(atime, 1.0, lambda a: 1.0 / (a * _adot(a, cosmo)))
    return cosmo.hubble_time_gyr * integral


def z_to_angular_diameter_gly(z: float, cosmo: Cosmology) -> float:
    _validate_z(z)
    dnow = z_to_comoving_now_gly(z, cosmo) / cosmo.hubble_time_gyr
    sx = math.sqrt(abs(cosmo.omega_k)) * dnow
    x = cosmo.omega_k * dnow * dnow
    if sx > 0.1:
        jratio = math.sinh(sx) / sx if cosmo.omega_k > 0 else math.sin(sx) / sx
    else:
        jratio = 1.0 + x / 6.0 + (x * x) / 120.0 + (x * x * x) / 5040.0
    return cosmo.hubble_time_gyr * dnow * (1.0 / (1.0 + z)) * jratio


def distance_gly_to_z(distance_gly: float, definition: str, cosmo: Cosmology) -> float:
    if distance_gly < 0:
        raise ConversionError("Distance must be non-negative.")
    if definition not in ("dnow", "dltt"):
        raise ConversionError("Distance definition must be dnow or dltt.")
    fn = z_to_comoving_now_gly if definition == "dnow" else z_to_light_travel_gly
    if distance_gly == 0:
        return 0.0
    lo, hi = 0.0, 1.0
    while fn(hi, cosmo) < distance_gly and hi < 1e6:
        hi *= 2.0
    if hi >= 1e6:
        raise ConversionError("Distance is beyond the supported redshift search range.")
    for _ in range(90):
        mid = (lo + hi) / 2.0
        if fn(mid, cosmo) < distance_gly:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2.0


def _validate_z(z: float) -> None:
    if z < 0:
        raise ConversionError("Redshift must be non-negative.")


def angle_to_rad(value: float, unit: str) -> float:
    if unit == "rad":
        return value
    if unit == "arcdeg":
        return math.radians(value)
    if unit == "arcmin":
        return math.radians(value / 60.0)
    if unit == "arcsec":
        return math.radians(value / 3600.0)
    raise ConversionError(f"Unsupported angular unit: {unit}")


def rad_to_angle(value: float, unit: str) -> float:
    if unit == "rad":
        return value
    if unit == "arcdeg":
        return math.degrees(value)
    if unit == "arcmin":
        return math.degrees(value) * 60.0
    if unit == "arcsec":
        return math.degrees(value) * 3600.0
    raise ConversionError(f"Unsupported angular unit: {unit}")


def length_to_m(value: float, unit: str) -> float:
    factors = {
        "m": 1.0,
        "km": 1000.0,
        "pc": PC_M,
        "kpc": 1000.0 * PC_M,
        "Mpc": 1e6 * PC_M,
        "au": AU_M,
        "lyr": LYR_M,
        "lGyr": 1e9 * LYR_M,
        "ft": FT_M,
        "mi": MI_M,
        "yd": YD_M,
    }
    try:
        return value * factors[unit]
    except KeyError as exc:
        raise ConversionError(f"Unsupported length unit: {unit}") from exc


def m_to_length(value: float, unit: str) -> float:
    factors = {
        "m": 1.0,
        "km": 1000.0,
        "pc": PC_M,
        "kpc": 1000.0 * PC_M,
        "Mpc": 1e6 * PC_M,
        "au": AU_M,
        "lyr": LYR_M,
        "lGyr": 1e9 * LYR_M,
        "ft": FT_M,
        "mi": MI_M,
        "yd": YD_M,
    }
    try:
        return value / factors[unit]
    except KeyError as exc:
        raise ConversionError(f"Unsupported length unit: {unit}") from exc


def convert_length_units(value: float, from_unit: str, to_unit: str) -> dict[str, Any]:
    result = m_to_length(length_to_m(value, from_unit), to_unit)
    return {"ok": True, "input": value, "input_unit": from_unit, "result": result, "result_unit": to_unit}


def frequency_to_hz(value: float, unit: str) -> float:
    factors = {"Hz": 1.0, "kHz": 1e3, "MHz": 1e6, "GHz": 1e9, "THz": 1e12}
    try:
        return value * factors[unit]
    except KeyError as exc:
        raise ConversionError(f"Unsupported frequency unit: {unit}") from exc


def hz_to_frequency(value: float, unit: str) -> float:
    factors = {"Hz": 1.0, "kHz": 1e3, "MHz": 1e6, "GHz": 1e9, "THz": 1e12}
    try:
        return value / factors[unit]
    except KeyError as exc:
        raise ConversionError(f"Unsupported frequency unit: {unit}") from exc


def wavelength_to_m(value: float, unit: str) -> float:
    factors = {"m": 1.0, "cm": 1e-2, "mm": 1e-3, "um": 1e-6, "nm": 1e-9, "angstrom": 1e-10}
    try:
        return value * factors[unit]
    except KeyError as exc:
        raise ConversionError(f"Unsupported wavelength unit: {unit}") from exc


def m_to_wavelength(value: float, unit: str) -> float:
    factors = {"m": 1.0, "cm": 1e-2, "mm": 1e-3, "um": 1e-6, "nm": 1e-9, "angstrom": 1e-10}
    try:
        return value / factors[unit]
    except KeyError as exc:
        raise ConversionError(f"Unsupported wavelength unit: {unit}") from exc


def spectral_band(wavelength_m: float) -> str:
    if wavelength_m >= 1e-2:
        return "Radio"
    if wavelength_m >= 1e-3:
        return "Millimeter radio"
    if wavelength_m >= 1e-4:
        return "Submillimeter"
    if wavelength_m >= 2.5e-5:
        return "Far-infrared"
    if wavelength_m >= 3e-6:
        return "Mid-infrared"
    if wavelength_m >= 7.5e-7:
        return "Near-infrared"
    if wavelength_m >= 3.8e-7:
        return "Optical"
    if wavelength_m >= 1e-8:
        return "Ultraviolet"
    if wavelength_m >= 1e-11:
        return "X-ray"
    return "Gamma ray"


def redshift_frequency(value: float, unit: str, redshift: float, direction: str, output_unit: str) -> dict[str, Any]:
    if redshift <= -1:
        raise ConversionError("Redshift must be greater than -1.")
    freq_hz = frequency_to_hz(value, unit)
    if direction == "rest-to-observed":
        result_hz = freq_hz / (1.0 + redshift)
    elif direction == "observed-to-rest":
        result_hz = freq_hz * (1.0 + redshift)
    else:
        raise ConversionError("Direction must be rest-to-observed or observed-to-rest.")
    return {"ok": True, "input": value, "input_unit": unit, "redshift": redshift, "direction": direction, "result": hz_to_frequency(result_hz, output_unit), "result_unit": output_unit}


def convert_frequency_wavelength(value: float, input_unit: str, output_unit: str) -> dict[str, Any]:
    if input_unit in FREQUENCY_UNITS:
        if value <= 0:
            raise ConversionError("Frequency must be greater than zero.")
        wavelength_m = C_LIGHT / frequency_to_hz(value, input_unit)
    elif input_unit in WAVELENGTH_UNITS:
        if value <= 0:
            raise ConversionError("Wavelength must be greater than zero.")
        wavelength_m = wavelength_to_m(value, input_unit)
    else:
        raise ConversionError(f"Unsupported input unit: {input_unit}")

    if output_unit in FREQUENCY_UNITS:
        result = hz_to_frequency(C_LIGHT / wavelength_m, output_unit)
    elif output_unit in WAVELENGTH_UNITS:
        result = m_to_wavelength(wavelength_m, output_unit)
    else:
        raise ConversionError(f"Unsupported output unit: {output_unit}")
    return {"ok": True, "input": value, "input_unit": input_unit, "result": result, "result_unit": output_unit, "wavelength_m": wavelength_m, "frequency_hz": C_LIGHT / wavelength_m, "band": spectral_band(wavelength_m)}


def length_to_mpc(value: float, unit: str) -> float:
    if unit not in LINEAR_UNITS:
        raise ConversionError(f"Unsupported linear-size unit: {unit}")
    return length_to_m(value, unit) / (1e6 * PC_M)


def mpc_to_length(value: float, unit: str) -> float:
    if unit not in LINEAR_UNITS:
        raise ConversionError(f"Unsupported linear-size unit: {unit}")
    return m_to_length(value * 1e6 * PC_M, unit)


def distance_to_redshift(value: float, unit: str, definition: str, cosmo: Cosmology) -> float:
    if value < 0:
        raise ConversionError("Distance must be non-negative.")
    if unit == "z":
        return value
    if unit == "a":
        if value <= 0:
            raise ConversionError("Expansion factor must be greater than zero.")
        return (1.0 - value) / value
    if unit in LENGTH_UNITS:
        return distance_gly_to_z(m_to_length(length_to_m(value, unit), "lGyr"), definition, cosmo)
    raise ConversionError(f"Unsupported distance unit: {unit}")


def angular_diameter_distance_mpc(method: str, z: float, cosmo: Cosmology) -> float:
    if method == "general":
        return m_to_length(z_to_angular_diameter_gly(z, cosmo) * 1e9 * LYR_M, "Mpc")
    raise ConversionError(f"Method {method} does not use angular diameter distance.")


def _validate_fit_cosmology(method: str, cosmo: Cosmology) -> None:
    return None


def convert(
    mode: str,
    size: float,
    size_unit: str,
    distance: float,
    distance_unit: str,
    output_unit: str,
    method: str = "general",
    distance_definition: str = "dnow",
    cosmo: Cosmology | None = None,
) -> dict[str, Any]:
    cosmo = cosmo or Cosmology()
    cosmo.validate()
    if method not in METHODS:
        raise ConversionError(f"Unsupported method: {method}")
    _validate_fit_cosmology(method, cosmo)
    if method == "Trigo":
        d_m = distance_to_m(distance, distance_unit, distance_definition, cosmo)
        if mode == "angular-to-linear":
            theta = angle_to_rad(size, size_unit)
            result_mpc = length_to_mpc(2.0 * d_m * math.tan(theta / 2.0), "m")
            result = mpc_to_length(result_mpc, output_unit)
            result_kind = "linear_size"
        elif mode == "linear-to-angular":
            linear_m = length_to_m(size, size_unit)
            theta = 2.0 * math.atan((linear_m / 2.0) / d_m)
            result = rad_to_angle(theta, output_unit)
            result_kind = "angular_size"
        else:
            raise ConversionError("Mode must be angular-to-linear or linear-to-angular.")
        z = distance_to_redshift(distance, distance_unit, distance_definition, cosmo) if distance_unit in {"z", "a"} else None
        da_mpc = m_to_length(d_m, "Mpc")
    else:
        z = distance_to_redshift(distance, distance_unit, distance_definition, cosmo)
        if method == "general" and not (1e-12 <= z <= 1100):
            raise ConversionError("General cosmology supports 0 < z <= 1100 for angular-size calculations.")
        da_mpc = angular_diameter_distance_mpc(method, z, cosmo)
        if mode == "angular-to-linear":
            theta = angle_to_rad(size, size_unit)
            result_mpc = theta * da_mpc
            result = mpc_to_length(result_mpc, output_unit)
            result_kind = "linear_size"
        elif mode == "linear-to-angular":
            linear_mpc = length_to_mpc(size, size_unit)
            theta = linear_mpc / da_mpc
            result = rad_to_angle(theta, output_unit)
            result_kind = "angular_size"
        else:
            raise ConversionError("Mode must be angular-to-linear or linear-to-angular.")
    return {
        "ok": True,
        "mode": mode,
        "method": method,
        "result": result,
        "result_unit": output_unit,
        "result_kind": result_kind,
        "angular_diameter_distance_Mpc": da_mpc,
        "redshift": z,
        "expansion_factor": None if z is None else 1.0 / (1.0 + z),
        "cosmology": {"h": cosmo.h, "omega_m": cosmo.omega_m, "omega_l": cosmo.omega_l, "omega_r": cosmo.omega_r, "omega_k": cosmo.omega_k},
    }


def distance_to_m(value: float, unit: str, definition: str, cosmo: Cosmology) -> float:
    if unit == "z":
        return length_to_m(z_to_comoving_now_gly(value, cosmo) if definition == "dnow" else z_to_light_travel_gly(value, cosmo), "lGyr")
    if unit == "a":
        z = (1.0 - value) / value
        return distance_to_m(z, "z", definition, cosmo)
    if unit in LENGTH_UNITS:
        return length_to_m(value, unit)
    raise ConversionError(f"Unsupported distance unit: {unit}")


def format_number(value: float) -> str:
    if value == 0 or 1e-4 <= abs(value) < 1e7:
        return f"{value:.10g}"
    return f"{value:.10e}"


def api_convert(params: dict[str, Any]) -> dict[str, Any]:
    model = str(params.get("model", "planck2018BAO"))
    custom = model == "custom"
    cosmo = Cosmology.from_model(
        model,
        float(params["h"]) if custom and params.get("h") not in (None, "") else None,
        float(params["omega_m"]) if custom and params.get("omega_m") not in (None, "") else None,
        float(params["omega_l"]) if custom and params.get("omega_l") not in (None, "") else None,
    )
    return convert(
        mode=str(params.get("mode", "angular-to-linear")),
        size=float(params["size"]),
        size_unit=str(params.get("size_unit", "arcsec")),
        distance=float(params["distance"]),
        distance_unit=str(params.get("distance_unit", "z")),
        output_unit=str(params.get("output_unit", "kpc")),
        method=str(params.get("method", "general")),
        distance_definition=str(params.get("distance_definition", "dnow")),
        cosmo=cosmo,
    )


def api_unit(params: dict[str, Any]) -> dict[str, Any]:
    return convert_length_units(float(params["value"]), str(params.get("from_unit", "pc")), str(params.get("to_unit", "au")))


def api_redshift_frequency(params: dict[str, Any]) -> dict[str, Any]:
    return redshift_frequency(
        float(params["value"]),
        str(params.get("unit", "GHz")),
        float(params.get("redshift", 0.0)),
        str(params.get("direction", "rest-to-observed")),
        str(params.get("output_unit", "GHz")),
    )


def api_wave(params: dict[str, Any]) -> dict[str, Any]:
    return convert_frequency_wavelength(float(params["value"]), str(params.get("input_unit", "GHz")), str(params.get("output_unit", "mm")))


HTML = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Astro Converter</title>
<style>
:root{color-scheme:light;--ink:#172024;--muted:#5c6b72;--line:#d9e1e5;--bg:#f5f7f8;--panel:#fff;--accent:#236d7a;--accent2:#b74b2d;--soft:#e9f2f3}
*{box-sizing:border-box}body{margin:0;font-family:Inter,ui-sans-serif,system-ui,-apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif;color:var(--ink);background:var(--bg)}main{max-width:1120px;margin:0 auto;padding:28px 18px 42px}
header{display:flex;align-items:flex-end;justify-content:space-between;gap:18px;margin-bottom:20px}h1{font-size:32px;line-height:1.05;margin:0}p{margin:0;color:var(--muted)}.grid{display:grid;grid-template-columns:1.2fr .8fr;gap:18px}.panel{background:var(--panel);border:1px solid var(--line);border-radius:8px;padding:18px}.formgrid{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:14px}.wide{grid-column:1/-1}label{display:block;font-size:13px;font-weight:650;margin-bottom:6px}input,select,button{font:inherit}input,select{width:100%;border:1px solid var(--line);border-radius:6px;background:#fff;padding:10px 11px;color:var(--ink)}.pair{display:grid;grid-template-columns:1fr 150px;gap:8px}.seg{display:flex;border:1px solid var(--line);border-radius:7px;overflow:hidden;background:#fff}.seg button{flex:1;border:0;border-right:1px solid var(--line);background:#fff;padding:10px 8px;cursor:pointer}.seg button:last-child{border-right:0}.seg button.active{background:var(--accent);color:#fff}.actions{display:flex;gap:10px;align-items:center;margin-top:16px}button.primary{border:0;border-radius:6px;background:var(--accent);color:#fff;padding:11px 16px;cursor:pointer}button.secondary{border:1px solid var(--line);border-radius:6px;background:#fff;padding:10px 14px;cursor:pointer}.result{font-size:34px;line-height:1.1;font-weight:750;margin:6px 0 8px;overflow-wrap:anywhere}.meta{display:grid;gap:8px;margin-top:14px}.meta div{display:flex;justify-content:space-between;gap:10px;border-top:1px solid var(--line);padding-top:8px}.meta span:first-child{color:var(--muted)}.error{color:#9a301b;background:#fff0ea;border:1px solid #f0c7b9;border-radius:6px;padding:10px;margin-top:12px;display:none}.note{font-size:13px;line-height:1.45}.models{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:8px}.hidden{display:none}.method-note{margin-top:10px;padding:10px;border-radius:6px;background:var(--soft);font-size:13px;color:#2a5259}.footer{margin-top:14px;font-size:13px;color:var(--muted)}.method-explain{margin-top:18px;padding:14px 16px;border:1px solid var(--line);border-radius:8px;background:#fff;font-size:13px;line-height:1.5;color:var(--muted)}.method-explain b{color:var(--ink)}@media(max-width:820px){.grid,.formgrid{grid-template-columns:1fr}.pair,.models{grid-template-columns:1fr}header{display:block}h1{font-size:27px}.result{font-size:27px}}
.tool-grid{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:18px;margin-top:18px}.tool-title{font-size:18px;font-weight:750;margin:0 0 12px}.stack{display:grid;gap:12px}.mini-result{font-size:24px;font-weight:750;line-height:1.15;overflow-wrap:anywhere}.band-pill{display:inline-block;margin-top:8px;padding:5px 8px;border-radius:999px;background:#eef3ed;color:#345a32;font-size:12px;font-weight:700}.inline-check{display:flex;align-items:center;gap:8px;font-size:13px;color:var(--muted)}.inline-check input{width:auto}@media(max-width:980px){.tool-grid{grid-template-columns:1fr}}@media(max-width:820px){.grid,.formgrid{grid-template-columns:1fr}.pair,.models{grid-template-columns:1fr}header{display:block}h1{font-size:27px}.result{font-size:27px}}
</style>
</head>
<body>
<main>
<header>
<div><h1>Astro Converter</h1><p>Angular sizes, astronomical distances, redshifted frequencies, and wavelength bands from one local Python program.</p></div>
<p class="note">Cosmology, unit conversion, and frequency tools for quick observing calculations.</p>
</header>
<div class="grid">
<section class="panel">
<div class="wide">
<label>Angular-size tool</label>
<div class="seg" id="modeSeg"><button data-mode="angular-to-linear" class="active">Angular to linear</button><button data-mode="linear-to-angular">Linear to angular</button></div>
</div>
<form id="calcForm" class="formgrid">
<div>
<label id="sizeLabel">Angular size</label>
<div class="pair"><input id="size" name="size" type="number" step="any" value="1" required><select id="sizeUnit" name="size_unit"></select></div>
</div>
<div>
<label>Distance</label>
<div class="pair"><input name="distance" type="number" step="any" value="1" required><select name="distance_unit" id="distanceUnit"></select></div>
</div>
<div>
<label id="outputLabel">Linear output unit</label>
<select id="outputUnit" name="output_unit"></select>
</div>
<div>
<label>Distance meaning for non-redshift inputs</label>
<select name="distance_definition"><option value="dnow">Comoving distance now</option><option value="dltt">Light travel time distance</option></select>
</div>
<div>
<label>Geometry model</label>
<select name="method" id="method">
<option value="general">FLRW cosmology</option><option value="Trigo">Local trigonometry</option>
</select>
</div>
<div>
<label>Cosmological model</label>
<select name="model" id="model"><option value="planck2018BAO">Planck 2018 + BAO</option><option value="planck2018">Planck 2018</option><option value="planck2016">Planck 2016</option><option value="wmap9">WMAP9</option><option value="custom">Custom</option></select>
</div>
<div class="wide models hidden" id="customCosmo">
<div><label>h</label><input name="h" type="number" step="any" value="0.7"></div>
<div><label>Omega_M</label><input name="omega_m" type="number" step="any" value="0.3"></div>
<div><label>Omega_L</label><input name="omega_l" type="number" step="any" value="0.7"></div>
</div>
<div class="wide method-note" id="methodNote"></div>
<div class="wide actions"><button class="primary" type="submit">Calculate</button><button class="secondary" type="button" id="swapBtn">Swap direction</button></div>
<div class="wide error" id="error"></div>
</form>
</section>
<aside class="panel">
<label>Result</label>
<div class="result" id="result">-</div>
<p id="resultCaption">Enter values and calculate.</p>
<div class="meta" id="meta"></div>
<p class="footer">API endpoint: <code>/api/convert</code>. The same engine is available through <code>python astro_converter.py convert --help</code>.</p>
</aside>
</div>
<div class="tool-grid">
<section class="panel">
<h2 class="tool-title">Distance and Size Units</h2>
<form id="unitForm" class="stack">
<div><label>Input value</label><div class="pair"><input id="unitValue" type="number" step="any" value="1"><select id="unitFrom"></select></div></div>
<div><label>Output unit</label><select id="unitTo"></select></div>
<div><button class="primary" type="submit">Convert</button></div>
<div><label>Result</label><div class="mini-result" id="unitResult">-</div></div>
</form>
</section>
<section class="panel">
<h2 class="tool-title">Frequency Redshift</h2>
<form id="redshiftForm" class="stack">
<div><label>Frequency</label><div class="pair"><input id="redFreq" type="number" step="any" value="230"><select id="redFreqUnit"></select></div></div>
<div><label>Redshift z</label><input id="redZ" type="number" step="any" value="2"></div>
<div><label>Direction</label><select id="redDirection"><option value="rest-to-observed">Rest to observed</option><option value="observed-to-rest">Observed to rest</option></select></div>
<div><label>Output unit</label><select id="redOutUnit"></select></div>
<div><button class="primary" type="submit">Redshift Frequency</button></div>
<div><label>Result</label><div class="mini-result" id="redResult">-</div></div>
</form>
</section>
<section class="panel">
<h2 class="tool-title">Frequency and Wavelength</h2>
<form id="waveForm" class="stack">
<div><label>Input</label><div class="pair"><input id="waveValue" type="number" step="any" value="230"><select id="waveInputUnit"></select></div></div>
<div><label>Output unit</label><select id="waveOutUnit"></select></div>
<label class="inline-check"><input id="showBand" type="checkbox" checked> Show approximate spectral band</label>
<div><button class="primary" type="submit">Convert</button></div>
<div><label>Result</label><div class="mini-result" id="waveResult">-</div><div id="bandResult"></div></div>
</form>
</section>
</div>
<section class="method-explain">
<b>Calculation notes:</b> Astro Converter uses standard astronomy and physics relations. The angular-size tool uses either local trigonometry, tan(theta / 2) = l / (2D), or an FLRW cosmology, where Friedmann-Lemaitre-Robertson-Walker describes a homogeneous and isotropic expanding universe. For FLRW distances, the app integrates the expansion history using radiation, matter, curvature, and lambda terms, then applies l = theta D_A. Distance-unit conversions use fixed physical constants, frequency redshift uses nu_obs = nu_rest / (1 + z), and frequency-wavelength conversion uses lambda = c / nu. Spectral bands are approximate labels for quick observing context; see SOURCES.md for provenance.
</section>
</main>
<script>
const angleUnits=[["arcsec","arcsec"],["arcmin","arcmin"],["arcdeg","arcdeg"],["rad","radians"]];
const linearUnits=[["kpc","kiloparsecs"],["Mpc","megaparsecs"],["pc","parsecs"],["au","astronomical units"],["km","kilometers"],["m","meters"],["ft","feet"],["mi","miles"],["yd","yards"]];
const distanceUnits=[["z","redshift z"],["a","expansion factor a"],["Mpc","megaparsecs"],["kpc","kiloparsecs"],["pc","parsecs"],["km","kilometers"],["m","meters"],["au","astronomical units"],["lyr","light years"],["lGyr","light gigayears"],["ft","feet"],["mi","miles"],["yd","yards"]];
const lengthFactors={m:1,km:1e3,au:149597870700,pc:30856775814671900,kpc:30856775814671900e3,Mpc:30856775814671900e6,lyr:9460730472580800,lGyr:9460730472580800e9,ft:0.3048,mi:1609.344,yd:0.9144};
const lengthUnits=[["pc","parsecs"],["kpc","kiloparsecs"],["Mpc","megaparsecs"],["au","astronomical units"],["lyr","light years"],["lGyr","light gigayears"],["km","kilometers"],["m","meters"],["ft","feet"],["mi","miles"],["yd","yards"]];
const freqFactors={Hz:1,kHz:1e3,MHz:1e6,GHz:1e9,THz:1e12};
const freqUnits=[["GHz","GHz"],["MHz","MHz"],["THz","THz"],["kHz","kHz"],["Hz","Hz"]];
const waveFactors={m:1,cm:1e-2,mm:1e-3,um:1e-6,nm:1e-9,angstrom:1e-10};
const waveUnits=[["mm","millimeters"],["um","microns"],["cm","centimeters"],["m","meters"],["nm","nanometers"],["angstrom","angstroms"],...freqUnits];
const notes={general:"Angular diameter distance from the FLRW cosmological integral. Best default for redshift-scale distances.",Trigo:"Uses l = 2 D tan(theta/2). Best for local Euclidean distances."};
let mode="angular-to-linear";
function fill(sel, items){sel.innerHTML="";for(const [v,t] of items){const o=document.createElement("option");o.value=v;o.textContent=t;sel.appendChild(o)}}
function configure(){const prevSize=sizeUnit.value;const prevOut=outputUnit.value;fill(distanceUnit,distanceUnits);methodNote.textContent=notes[method.value];if(mode==="angular-to-linear"){sizeLabel.textContent="Angular size";outputLabel.textContent="Linear output unit";fill(sizeUnit,angleUnits);fill(outputUnit,linearUnits);sizeUnit.value=angleUnits.some(u=>u[0]===prevSize)?prevSize:"arcsec";outputUnit.value=linearUnits.some(u=>u[0]===prevOut)?prevOut:"kpc"}else{sizeLabel.textContent="Linear size";outputLabel.textContent="Angular output unit";fill(sizeUnit,linearUnits);fill(outputUnit,angleUnits);sizeUnit.value=linearUnits.some(u=>u[0]===prevSize)?prevSize:"kpc";outputUnit.value=angleUnits.some(u=>u[0]===prevOut)?prevOut:"arcsec"}}
function fmt(x){if(x===null||x===undefined||Number.isNaN(x))return "-";const ax=Math.abs(x);return (x===0||ax>=1e-4&&ax<1e7)?Number(x).toPrecision(10).replace(/\.?0+$/,""):Number(x).toExponential(10)}
modeSeg.addEventListener("click",e=>{if(e.target.dataset.mode){mode=e.target.dataset.mode;[...modeSeg.children].forEach(b=>b.classList.toggle("active",b.dataset.mode===mode));configure()}});
swapBtn.addEventListener("click",()=>{mode=mode==="angular-to-linear"?"linear-to-angular":"angular-to-linear";[...modeSeg.children].forEach(b=>b.classList.toggle("active",b.dataset.mode===mode));configure()});
model.addEventListener("change",()=>customCosmo.classList.toggle("hidden",model.value!=="custom"));
method.addEventListener("change",()=>methodNote.textContent=notes[method.value]);
calcForm.addEventListener("submit",async e=>{e.preventDefault();error.style.display="none";const fd=new FormData(calcForm);fd.set("mode",mode);const body=Object.fromEntries(fd.entries());try{const r=await fetch("/api/convert",{method:"POST",headers:{"Content-Type":"application/json"},body:JSON.stringify(body)});const data=await r.json();if(!data.ok)throw new Error(data.error);result.textContent=fmt(data.result)+" "+data.result_unit;resultCaption.textContent=data.result_kind==="linear_size"?"Physical size":"Angular size";meta.innerHTML=`<div><span>Angular diameter distance</span><b>${fmt(data.angular_diameter_distance_Mpc)} Mpc</b></div><div><span>Redshift</span><b>${fmt(data.redshift)}</b></div><div><span>Expansion factor</span><b>${fmt(data.expansion_factor)}</b></div><div><span>Omega_K</span><b>${fmt(data.cosmology.omega_k)}</b></div>`}catch(err){error.textContent=err.message;error.style.display="block"}});
function lengthConvert(value,from,to){return value*lengthFactors[from]/lengthFactors[to]}
function freqToHz(value,unit){return value*freqFactors[unit]}
function hzToFreq(value,unit){return value/freqFactors[unit]}
function inputToMeters(value,unit){return freqFactors[unit]?299792458/freqToHz(value,unit):value*waveFactors[unit]}
function metersToOutput(value,unit){return freqFactors[unit]?hzToFreq(299792458/value,unit):value/waveFactors[unit]}
function bandForMeters(m){if(m>=1e-2)return"Radio";if(m>=1e-3)return"Millimeter radio";if(m>=1e-4)return"Submillimeter";if(m>=2.5e-5)return"Far-infrared";if(m>=3e-6)return"Mid-infrared";if(m>=7.5e-7)return"Near-infrared";if(m>=3.8e-7)return"Optical";if(m>=1e-8)return"Ultraviolet";if(m>=1e-11)return"X-ray";return"Gamma ray"}
fill(unitFrom,lengthUnits);fill(unitTo,lengthUnits);unitFrom.value="pc";unitTo.value="au";
fill(redFreqUnit,freqUnits);fill(redOutUnit,freqUnits);redFreqUnit.value="GHz";redOutUnit.value="GHz";
fill(waveInputUnit,waveUnits);fill(waveOutUnit,waveUnits);waveInputUnit.value="GHz";waveOutUnit.value="mm";
unitForm.addEventListener("submit",e=>{e.preventDefault();const out=lengthConvert(Number(unitValue.value),unitFrom.value,unitTo.value);unitResult.textContent=fmt(out)+" "+unitTo.value});
redshiftForm.addEventListener("submit",e=>{e.preventDefault();const z=Number(redZ.value);if(z<-1){redResult.textContent="z must be greater than -1";return}const fHz=freqToHz(Number(redFreq.value),redFreqUnit.value);const outHz=redDirection.value==="rest-to-observed"?fHz/(1+z):fHz*(1+z);redResult.textContent=fmt(hzToFreq(outHz,redOutUnit.value))+" "+redOutUnit.value});
waveForm.addEventListener("submit",e=>{e.preventDefault();const meters=inputToMeters(Number(waveValue.value),waveInputUnit.value);const out=metersToOutput(meters,waveOutUnit.value);waveResult.textContent=fmt(out)+" "+waveOutUnit.value;bandResult.innerHTML=showBand.checked?`<span class="band-pill">${bandForMeters(meters)}</span>`:""});
configure();
</script>
</body>
</html>"""


class AppHandler(BaseHTTPRequestHandler):
    server_version = "AstroConverter/1.0"

    def log_message(self, fmt: str, *args: Any) -> None:
        sys.stderr.write("[%s] %s\n" % (self.log_date_time_string(), fmt % args))

    def do_GET(self) -> None:
        parsed = urlparse(self.path)
        if parsed.path == "/":
            self._send(HTTPStatus.OK, HTML, "text/html; charset=utf-8")
        elif parsed.path == "/api/convert":
            query = {k: v[-1] for k, v in parse_qs(parsed.query).items()}
            self._handle_api(query, api_convert)
        elif parsed.path == "/api/unit":
            query = {k: v[-1] for k, v in parse_qs(parsed.query).items()}
            self._handle_api(query, api_unit)
        elif parsed.path == "/api/redshift-frequency":
            query = {k: v[-1] for k, v in parse_qs(parsed.query).items()}
            self._handle_api(query, api_redshift_frequency)
        elif parsed.path == "/api/frequency-wavelength":
            query = {k: v[-1] for k, v in parse_qs(parsed.query).items()}
            self._handle_api(query, api_wave)
        else:
            self._send(HTTPStatus.NOT_FOUND, "Not found", "text/plain; charset=utf-8")

    def do_POST(self) -> None:
        handlers = {
            "/api/convert": api_convert,
            "/api/unit": api_unit,
            "/api/redshift-frequency": api_redshift_frequency,
            "/api/frequency-wavelength": api_wave,
        }
        handler = handlers.get(urlparse(self.path).path)
        if handler is None:
            self._send(HTTPStatus.NOT_FOUND, "Not found", "text/plain; charset=utf-8")
            return
        length = int(self.headers.get("Content-Length", "0"))
        raw = self.rfile.read(length).decode("utf-8")
        try:
            payload = json.loads(raw or "{}")
        except json.JSONDecodeError as exc:
            self._send_json({"ok": False, "error": f"Invalid JSON: {exc}"}, HTTPStatus.BAD_REQUEST)
            return
        self._handle_api(payload, handler)

    def _handle_api(self, payload: dict[str, Any], handler=api_convert) -> None:
        try:
            self._send_json(handler(payload))
        except Exception as exc:
            self._send_json({"ok": False, "error": str(exc)}, HTTPStatus.BAD_REQUEST)

    def _send_json(self, data: dict[str, Any], status: HTTPStatus = HTTPStatus.OK) -> None:
        self._send(status, json.dumps(data, indent=2), "application/json; charset=utf-8")

    def _send(self, status: HTTPStatus, body: str, content_type: str) -> None:
        encoded = body.encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(encoded)))
        self.end_headers()
        self.wfile.write(encoded)


def run_web(host: str, port: int, open_browser: bool) -> None:
    server = None
    last_error = None
    candidate_ports = [port] if port == 0 else range(port, port + 25)
    for candidate in candidate_ports:
        try:
            server = ThreadingHTTPServer((host, candidate), AppHandler)
            if candidate != port and port != 0:
                print(f"Port {port} is busy; using {candidate} instead.")
            break
        except OSError as exc:
            last_error = exc
            if exc.errno != errno.EADDRINUSE or port == 0:
                raise
    if server is None:
        raise OSError(f"Could not bind a local server near port {port}: {last_error}")
    url = f"http://{host}:{server.server_address[1]}/"
    print(f"Serving Astro Converter at {url}")
    if open_browser:
        webbrowser.open(url)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nStopping server.")
    finally:
        server.server_close()


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Astro converter for angular sizes, distances, redshift, frequency, and wavelength.")
    sub = parser.add_subparsers(dest="command")
    web = sub.add_parser("web", help="start the browser interface")
    web.add_argument("--host", default="127.0.0.1")
    web.add_argument("--port", type=int, default=8765)
    web.add_argument("--no-open", action="store_true", help="do not open a browser tab")

    conv = sub.add_parser("convert", help="run one terminal conversion")
    conv.add_argument("--mode", choices=("angular-to-linear", "linear-to-angular"), default="angular-to-linear")
    conv.add_argument("--size", type=float, required=True)
    conv.add_argument("--size-unit", required=True, help=f"input unit: {', '.join(ANGLE_UNITS + LINEAR_UNITS)}")
    conv.add_argument("--distance", type=float, required=True)
    conv.add_argument("--distance-unit", default="z", choices=DISTANCE_UNITS)
    conv.add_argument("--output-unit", default=None, help="defaults to kpc for linear output or arcsec for angular output")
    conv.add_argument("--method", default="general", choices=METHODS)
    conv.add_argument("--distance-definition", default="dnow", choices=("dnow", "dltt"))
    conv.add_argument("--model", default="planck2018BAO", choices=tuple(MODEL_PRESETS.keys()))
    conv.add_argument("--h", type=float)
    conv.add_argument("--omega-m", type=float)
    conv.add_argument("--omega-l", type=float)
    conv.add_argument("--json", action="store_true", help="print machine-readable JSON")

    unit = sub.add_parser("unit", help="convert astronomical distance and size units")
    unit.add_argument("--value", type=float, required=True)
    unit.add_argument("--from-unit", required=True, choices=LENGTH_UNITS)
    unit.add_argument("--to-unit", required=True, choices=LENGTH_UNITS)
    unit.add_argument("--json", action="store_true")

    redfreq = sub.add_parser("redshift-frequency", help="redshift a rest or observed frequency")
    redfreq.add_argument("--value", type=float, required=True)
    redfreq.add_argument("--unit", default="GHz", choices=FREQUENCY_UNITS)
    redfreq.add_argument("--redshift", type=float, required=True)
    redfreq.add_argument("--direction", choices=("rest-to-observed", "observed-to-rest"), default="rest-to-observed")
    redfreq.add_argument("--output-unit", default="GHz", choices=FREQUENCY_UNITS)
    redfreq.add_argument("--json", action="store_true")

    wave = sub.add_parser("frequency-wavelength", help="convert frequency to wavelength or wavelength to frequency")
    wave.add_argument("--value", type=float, required=True)
    wave.add_argument("--input-unit", required=True, choices=FREQUENCY_UNITS + WAVELENGTH_UNITS)
    wave.add_argument("--output-unit", required=True, choices=FREQUENCY_UNITS + WAVELENGTH_UNITS)
    wave.add_argument("--json", action="store_true")
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command in (None, "web"):
        run_web(getattr(args, "host", "127.0.0.1"), getattr(args, "port", 8765), not getattr(args, "no_open", False))
        return 0
    if args.command == "convert":
        try:
            out_unit = args.output_unit or ("kpc" if args.mode == "angular-to-linear" else "arcsec")
            cosmo = Cosmology.from_model(args.model, args.h, args.omega_m, args.omega_l)
            result = convert(args.mode, args.size, args.size_unit, args.distance, args.distance_unit, out_unit, args.method, args.distance_definition, cosmo)
        except Exception as exc:
            print(f"error: {exc}", file=sys.stderr)
            return 2
        if args.json:
            print(json.dumps(result, indent=2))
        else:
            print(f"{result['result_kind']}: {format_number(result['result'])} {result['result_unit']}")
            print(f"angular_diameter_distance: {format_number(result['angular_diameter_distance_Mpc'])} Mpc")
            if result["redshift"] is not None:
                print(f"redshift: {format_number(result['redshift'])}")
                print(f"expansion_factor: {format_number(result['expansion_factor'])}")
        return 0
    if args.command == "unit":
        try:
            result = convert_length_units(args.value, args.from_unit, args.to_unit)
        except Exception as exc:
            print(f"error: {exc}", file=sys.stderr)
            return 2
        print(json.dumps(result, indent=2) if args.json else f"{format_number(result['result'])} {result['result_unit']}")
        return 0
    if args.command == "redshift-frequency":
        try:
            result = redshift_frequency(args.value, args.unit, args.redshift, args.direction, args.output_unit)
        except Exception as exc:
            print(f"error: {exc}", file=sys.stderr)
            return 2
        print(json.dumps(result, indent=2) if args.json else f"{format_number(result['result'])} {result['result_unit']}")
        return 0
    if args.command == "frequency-wavelength":
        try:
            result = convert_frequency_wavelength(args.value, args.input_unit, args.output_unit)
        except Exception as exc:
            print(f"error: {exc}", file=sys.stderr)
            return 2
        if args.json:
            print(json.dumps(result, indent=2))
        else:
            print(f"{format_number(result['result'])} {result['result_unit']}")
            print(f"band: {result['band']}")
        return 0
    parser.print_help()
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
