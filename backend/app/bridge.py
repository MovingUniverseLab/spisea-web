"""SPISEA object construction, isochrone LRU cache, and table serialization."""

from __future__ import annotations

import ast
import glob
import io
import json
import os
import re
import threading
import uuid
import zipfile
from collections import OrderedDict
from typing import Any

import numpy as np
from astropy.table import Table

import spisea
from spisea import atmospheres as atm
from spisea import evolution, ifmr, reddening, synthetic as syn
from spisea.imf import imf, multiplicity

from app.web_filter_aliases import normalize_web_filter_obs_string

from app.models import (
    AtmFunc,
    BSEDictParams,
    ClusterFitsBatchRequest,
    ClusterRequest,
    ClusterResponse,
    EvoModel,
    IfmrKind,
    ImfParams,
    ImfPreset,
    IsochroneCmdRequest,
    IsochroneParams,
    MultiplicityKind,
    MultiplicityResolvedDKParams,
    MultiplicityUnresolvedParams,
    RedLaw,
)

_ISO_LOCK = threading.Lock()
_ISO_CACHE: OrderedDict[str, syn.IsochronePhot] = OrderedDict()
_MAX_ISO_ENTRIES = 16

_META_FILTERS_CACHE: list[str] | None = None


def normalize_iso_params_for_web(ip: IsochroneParams) -> IsochroneParams:
    nf = [normalize_web_filter_obs_string(f) for f in ip.filters]
    if nf == list(ip.filters):
        return ip
    return ip.model_copy(update={"filters": nf})


def normalize_cluster_request_for_web(req: ClusterRequest) -> ClusterRequest:
    nip = normalize_iso_params_for_web(req.isochrone)
    my = normalize_web_filter_obs_string(req.mag_y_filter)
    mx = normalize_web_filter_obs_string(req.mag_x_filter)
    if nip is req.isochrone and my == req.mag_y_filter and mx == req.mag_x_filter:
        return req
    return req.model_copy(update={"isochrone": nip, "mag_y_filter": my, "mag_x_filter": mx})


def normalize_isochrone_cmd_request_for_web(body: IsochroneCmdRequest) -> IsochroneCmdRequest:
    nip = normalize_iso_params_for_web(body.isochrone)
    my = normalize_web_filter_obs_string(body.mag_y_filter)
    mx = normalize_web_filter_obs_string(body.mag_x_filter)
    if nip is body.isochrone and my == body.mag_y_filter and mx == body.mag_x_filter:
        return body
    return body.model_copy(update={"isochrone": nip, "mag_y_filter": my, "mag_x_filter": mx})


def _validate_cluster_request(req: ClusterRequest) -> None:
    """Enforce COSMIC-specific constraints before doing expensive work."""
    if req.isochrone.evo_model != EvoModel.cosmic:
        return
    if req.multiplicity == MultiplicityKind.none:
        raise ValueError(
            "The COSMIC evolution model evolves binaries, so it requires a "
            "multiplicity model. Choose resolved_dk, unresolved_lu13, or "
            "moedi_stefano."
        )
    if req.include_unresolved_spectrum:
        raise ValueError(
            "Unresolved cluster spectra are not supported with the COSMIC "
            "evolution model."
        )


def clear_isochrone_cache() -> None:
    """Clear LRU isochrone cache (for tests)."""
    global _META_FILTERS_CACHE
    with _ISO_LOCK:
        _ISO_CACHE.clear()
    _META_FILTERS_CACHE = None


def default_iso_dir() -> str:
    d = os.environ.get("SPISEA_WEB_ISO_DIR")
    if d:
        os.makedirs(d, exist_ok=True)
        return d
    base = os.path.join(os.path.expanduser("~"), ".cache", "spisea_web", "isochrones")
    os.makedirs(base, exist_ok=True)
    return base


def _iso_cache_key(ip: IsochroneParams) -> str:
    payload = {
        "log_age": ip.log_age,
        "aks": ip.aks,
        "distance": ip.distance,
        "metallicity": ip.metallicity,
        "mass_sampling": ip.mass_sampling,
        "filters": list(ip.filters),
        "evo_model": ip.evo_model.value,
        "red_law": ip.red_law.value,
        "atm_func": ip.atm_func.value,
    }
    if ip.evo_model == EvoModel.cosmic:
        cp = ip.cosmic_params or BSEDictParams()
        payload["cosmic_params"] = cp.to_bse_dict()
        payload["cosmic_keep_disrupted_companions"] = ip.cosmic_keep_disrupted_companions
    return json.dumps(payload, sort_keys=True)


def _make_evo_model(ip: IsochroneParams):
    kind = ip.evo_model
    if kind == EvoModel.mistv1:
        return evolution.MISTv1()
    if kind == EvoModel.merged_baraffe_pisa_ekstrom_parsec:
        return evolution.MergedBaraffePisaEkstromParsec()
    if kind == EvoModel.merged_pisa_ekstrom_parsec:
        return evolution.MergedPisaEkstromParsec()
    if kind == EvoModel.cosmic:
        cp = ip.cosmic_params or BSEDictParams()
        return evolution.COSMIC(
            BSEDict=cp.to_bse_dict(),
            keep_disrupted_companions=ip.cosmic_keep_disrupted_companions,
            keep_COSMIC_tables=False,
        )
    raise ValueError(f"Unknown evo_model {kind}")


def _make_red_law(kind: RedLaw):
    if kind == RedLaw.nishiyama09:
        return reddening.RedLawNishiyama09()
    if kind == RedLaw.cardelli:
        return reddening.RedLawCardelli()
    if kind == RedLaw.schlafly16:
        return reddening.RedLawSchlafly16()
    if kind == RedLaw.hosek18b:
        return reddening.RedLawHosek18b()
    raise ValueError(f"Unknown red_law {kind}")


def _make_atm_func(kind: AtmFunc):
    if kind == AtmFunc.merged:
        return atm.get_merged_atmosphere
    if kind == AtmFunc.merged_bb_supplement:
        return atm.get_merged_atmosphere_w_bb_supplement
    if kind == AtmFunc.castelli:
        return atm.get_castelli_atmosphere
    if kind == AtmFunc.phoenixv16:
        return atm.get_phoenixv16_atmosphere
    if kind == AtmFunc.btsettl_2015:
        return atm.get_BTSettl_2015_atmosphere
    raise ValueError(f"Unknown atm_func {kind}")


def _make_multiplicity(
    kind: MultiplicityKind,
    unresolved: MultiplicityUnresolvedParams | None,
    resolved_dk: MultiplicityResolvedDKParams | None,
):
    if kind == MultiplicityKind.none:
        return None
    if kind == MultiplicityKind.unresolved_lu13:
        if unresolved is None:
            return multiplicity.MultiplicityUnresolved()
        return multiplicity.MultiplicityUnresolved(
            MF_amp=unresolved.mf_amp,
            MF_power=unresolved.mf_power,
            CSF_amp=unresolved.csf_amp,
            CSF_power=unresolved.csf_power,
            CSF_max=unresolved.csf_max,
            q_power=unresolved.q_power,
            q_min=unresolved.q_min,
            companion_max=unresolved.companion_max,
        )
    if kind == MultiplicityKind.resolved_dk:
        if resolved_dk is None:
            return multiplicity.MultiplicityResolvedDK(CSF_max=1, companion_max=True)
        return multiplicity.MultiplicityResolvedDK(
            a_amp=resolved_dk.a_amp,
            a_break=resolved_dk.a_break,
            a_slope1=resolved_dk.a_slope1,
            a_slope2=resolved_dk.a_slope2,
            a_std_slope=resolved_dk.a_std_slope,
            a_std_intercept=resolved_dk.a_std_intercept,
            MF_amp=resolved_dk.mf_amp,
            MF_power=resolved_dk.mf_power,
            CSF_amp=resolved_dk.csf_amp,
            CSF_power=resolved_dk.csf_power,
            CSF_max=resolved_dk.csf_max,
            q_power=resolved_dk.q_power,
            q_min=resolved_dk.q_min,
            companion_max=resolved_dk.companion_max,
        )
    if kind == MultiplicityKind.moedi_stefano:
        return multiplicity.Multiplicity_MoeDiStefano()
    raise ValueError(f"Unknown multiplicity {kind}")


def _make_ifmr(kind: IfmrKind, seed: int | None):
    if kind == IfmrKind.none:
        return None
    if kind == IfmrKind.raithel18:
        return ifmr.IFMR_Raithel18(seed=seed)
    if kind == IfmrKind.spera15:
        return ifmr.IFMR_Spera15(seed=seed)
    if kind == IfmrKind.n20_sukhbold:
        return ifmr.IFMR_N20_Sukhbold(seed=seed)
    raise ValueError(f"Unknown IFMR {kind}")


def _default_imf_segments(preset: ImfPreset) -> tuple[np.ndarray, np.ndarray]:
    if preset == ImfPreset.kroupa_2001:
        return np.array([0.01, 0.08, 0.5, 1.0, np.inf]), np.array([-0.3, -1.3, -2.3, -2.3])
    if preset == ImfPreset.salpeter1955:
        return np.array([0.40, 10.0]), np.array([-2.3])
    if preset == ImfPreset.miller_scalo_1979:
        return np.array([0.1, 1.0, 10.0, np.inf]), np.array([-1.4, -2.5, -3.3])
    if preset == ImfPreset.kennicutt_1983:
        return np.array([0.1, 1.0, np.inf]), np.array([-1.4, -2.5])
    if preset == ImfPreset.weidner_kroupa_2004:
        return np.array([0.01, 0.08, 0.5, 1.0, np.inf]), np.array([-0.3, -1.3, -2.3, -2.35])
    raise ValueError(f"Unknown IMF preset {preset}")


def _make_imf(p: ImfParams, mult):
    """Construct IMF object (seed applied later via imf.rng for all presets)."""
    if p.mass_limits and p.powers:
        limits = np.array(p.mass_limits, dtype=float)
        powers = np.array(p.powers, dtype=float)
        return imf.IMF_broken_powerlaw(limits, powers, multiplicity=mult)
    if p.preset == ImfPreset.custom_broken_powerlaw:
        raise ValueError("custom_broken_powerlaw requires mass_limits and powers")
    limits, powers = _default_imf_segments(p.preset)
    return imf.IMF_broken_powerlaw(limits, powers, multiplicity=mult)


def mag_column_for_filter(filt: str) -> str:
    return "m_" + syn.get_filter_col_name(filt)


def _cosmic_atm_grid_dir(iso_dir: str) -> str:
    """
    COSMIC builds an atmosphere grid (not a SPISEA isochrone) keyed only by
    AKs/distance/metallicity, so cache it in a dedicated subdirectory to avoid
    colliding with regular IsochronePhot FITS files.
    """
    d = os.path.join(iso_dir, "cosmic_atm")
    os.makedirs(d, exist_ok=True)
    return d


def _build_isochrone_uncached(ip: IsochroneParams, iso_dir: str) -> syn.IsochronePhot:
    evo = _make_evo_model(ip)
    red = _make_red_law(ip.red_law)
    atm_func = _make_atm_func(ip.atm_func)
    if ip.evo_model == EvoModel.cosmic:
        return syn.IsochronePhotExternalEvolution(
            ip.log_age,
            ip.aks,
            ip.distance,
            metallicity=ip.metallicity,
            evo_model=evo,
            atm_func=atm_func,
            red_law=red,
            filters=ip.filters,
            mass_sampling=ip.mass_sampling,
            atm_grid_dir=_cosmic_atm_grid_dir(iso_dir),
            recomp=False,
        )
    return syn.IsochronePhot(
        ip.log_age,
        ip.aks,
        ip.distance,
        metallicity=ip.metallicity,
        evo_model=evo,
        atm_func=atm_func,
        red_law=red,
        filters=ip.filters,
        mass_sampling=ip.mass_sampling,
        iso_dir=iso_dir,
        recomp=False,
        verbose=False,
    )


def _isochrone_for_unresolved_cluster(ip: IsochroneParams, iso: syn.IsochronePhot) -> syn.Isochrone:
    """
    UnresolvedCluster needs iso.spec_list. IsochronePhot read from the FITS cache
    only has ``points`` (magnitudes), not spectra — build a base Isochrone with the
    same stellar inputs when spectra are missing.
    """
    sl = getattr(iso, "spec_list", None)
    if sl:
        return iso
    evo = _make_evo_model(ip)
    red = _make_red_law(ip.red_law)
    atm_func = _make_atm_func(ip.atm_func)
    return syn.Isochrone(
        ip.log_age,
        ip.aks,
        ip.distance,
        metallicity=ip.metallicity,
        evo_model=evo,
        atm_func=atm_func,
        red_law=red,
        mass_sampling=ip.mass_sampling,
        wave_range=[3000, 52000],
        rebin=True,
        verbose=False,
    )


def get_isochrone(ip: IsochroneParams, iso_dir: str | None = None) -> syn.IsochronePhot:
    """Return cached IsochronePhot for identical isochrone parameters."""
    ip = normalize_iso_params_for_web(ip)
    base = iso_dir or default_iso_dir()
    key = _iso_cache_key(ip) + "|" + os.path.abspath(base)
    with _ISO_LOCK:
        if key in _ISO_CACHE:
            _ISO_CACHE.move_to_end(key)
            return _ISO_CACHE[key]
        iso = _build_isochrone_uncached(ip, base)
        _ISO_CACHE[key] = iso
        while len(_ISO_CACHE) > _MAX_ISO_ENTRIES:
            _ISO_CACHE.popitem(last=False)
        return iso


def _isochrone_cmd_points(
    iso: syn.IsochronePhot,
    mag_y_col: str,
    mag_x_col: str,
    max_points: int,
) -> dict[str, list[float]]:
    t = iso.points
    if mag_y_col not in t.colnames or mag_x_col not in t.colnames:
        raise ValueError(f"Missing magnitude columns {mag_y_col} or {mag_x_col}")
    my = np.asarray(t[mag_y_col], dtype=float)
    mx = np.asarray(t[mag_x_col], dtype=float)
    n = len(my)
    if n > max_points:
        idx = np.linspace(0, n - 1, max_points).astype(int)
        my = my[idx]
        mx = mx[idx]
    color = (my - mx).tolist()
    mag = my.tolist()
    return {"color": color, "mag": mag}


def _serialize_column(col: Any) -> list[Any]:
    if np.ma.isMaskedArray(col):
        col = col.filled(np.nan)
    if col.dtype == bool or col.dtype == np.bool_:
        return [bool(x) for x in np.asarray(col)]
    if np.issubdtype(col.dtype, np.integer):
        return [int(x) for x in np.asarray(col).flat]
    arr = np.asarray(col, dtype=float)
    out = []
    for v in arr.flat:
        if np.isnan(v) or np.isinf(v):
            out.append(None)
        else:
            out.append(float(v))
    return out


def _table_to_column_dict(tbl: Table) -> dict[str, list[Any]]:
    data: dict[str, list[Any]] = {}
    for name in tbl.colnames:
        col = tbl[name]
        if col.dtype.kind in ("O", "S", "U"):
            continue
        data[name] = _serialize_column(col)
    return data


def _maybe_subsample(tbl: Table, max_stars: int, seed: int | None) -> tuple[Table, int, bool]:
    n = len(tbl)
    if n <= max_stars:
        return tbl, n, False
    rng = np.random.default_rng(seed)
    idx = rng.choice(n, size=max_stars, replace=False)
    idx.sort()
    return tbl[idx], n, True


def _build_companion_hist_data(
    stars_all: Table,
    stars_sub: Table,
    selected_idx: np.ndarray,
    companions_tbl: Table | None,
) -> dict[str, list[Any]]:
    """
    Build histogram helper arrays for companion-aware LF/MF modes.

    Returned arrays are aligned to the subsampled `stars_sub` systems:
      - system_mass: star_systems.systemMass if available, else primary mass
      - system_luminosity: primary L plus summed companion L per system (when available)
      - companion_system_idx: row index into the subsampled stars_sub table
      - companion_mass / companion_mass_current / companion_luminosity: companion properties
        for object-level histograms (use mass_current for remnant masses when present)
    """
    system_mass = np.asarray(stars_sub["mass"], dtype=float)
    if "systemMass" in stars_sub.colnames:
        system_mass = np.asarray(stars_sub["systemMass"], dtype=float)

    system_lum = np.asarray(stars_sub["L"], dtype=float)
    companion_system_idx = np.array([], dtype=np.int64)
    companion_mass = np.array([], dtype=float)
    companion_mass_current = np.array([], dtype=float)
    companion_lum = np.array([], dtype=float)
    companion_phase = np.array([], dtype=float)

    if (
        companions_tbl is not None
        and len(companions_tbl) > 0
        and "system_idx" in companions_tbl.colnames
    ):
        idx_all = np.asarray(companions_tbl["system_idx"])
        try:
            idx_all = np.nan_to_num(idx_all, nan=-1).astype(np.int64)
        except (TypeError, ValueError):
            idx_all = np.array([], dtype=np.int64)

        sub_lookup = np.full(len(stars_all), -1, dtype=np.int64)
        sub_lookup[selected_idx] = np.arange(len(selected_idx), dtype=np.int64)
        valid = (idx_all >= 0) & (idx_all < len(stars_all))
        if np.any(valid):
            sub_idx = sub_lookup[idx_all[valid]]
            in_sub = sub_idx >= 0
            if np.any(in_sub):
                companion_system_idx = sub_idx[in_sub]

                if "mass" in companions_tbl.colnames:
                    companion_mass = np.asarray(companions_tbl["mass"])[valid][in_sub].astype(float)
                else:
                    companion_mass = np.full(companion_system_idx.shape, np.nan, dtype=float)

                if "mass_current" in companions_tbl.colnames:
                    companion_mass_current = np.asarray(companions_tbl["mass_current"], dtype=float)[
                        valid
                    ][in_sub]
                else:
                    companion_mass_current = np.full(
                        companion_system_idx.shape, np.nan, dtype=float
                    )

                if "phase" in companions_tbl.colnames:
                    companion_phase = np.asarray(companions_tbl["phase"], dtype=float)[valid][
                        in_sub
                    ]
                else:
                    companion_phase = np.full(companion_system_idx.shape, np.nan, dtype=float)

                if "L" in companions_tbl.colnames:
                    companion_lum = np.asarray(companions_tbl["L"])[valid][in_sub].astype(float)
                    np.add.at(system_lum, companion_system_idx, np.nan_to_num(companion_lum, nan=0.0))
                else:
                    companion_lum = np.full(companion_system_idx.shape, np.nan, dtype=float)

    return {
        "system_mass": _serialize_column(system_mass),
        "system_luminosity": _serialize_column(system_lum),
        "companion_system_idx": _serialize_column(companion_system_idx),
        "companion_mass": _serialize_column(companion_mass),
        "companion_mass_current": _serialize_column(companion_mass_current),
        "companion_luminosity": _serialize_column(companion_lum),
        "companion_phase": _serialize_column(companion_phase),
    }


def _subsample_spectrum_1d(
    wave: np.ndarray, flux: np.ndarray, max_points: int
) -> tuple[np.ndarray, np.ndarray]:
    n = len(wave)
    if n <= max_points:
        return wave, flux
    idx = np.linspace(0, n - 1, max_points).astype(int)
    return wave[idx], flux[idx]


def _table_to_fits_bytes(tbl: Table) -> bytes:
    bio = io.BytesIO()
    tbl.write(bio, format="fits", overwrite=True)
    return bio.getvalue()


def _empty_companions_table() -> Table:
    """
    Return a valid empty companions table for FITS export fallback.

    Some SPISEA multiplicity configurations can produce no companion rows, and
    in rare cases no companions table object at all. The web download contract
    is to include companions.fits whenever multiplicity is enabled.
    """
    return Table({"system_idx": np.array([], dtype=np.int64)})


def _fallback_companions_table_from_star_systems(star_systems: Table) -> Table:
    """
    Build the best-effort companions table when SPISEA doesn't expose one.

    If `N_companions` is present on star_systems, construct `system_idx` rows
    matching the implied companion membership. Otherwise return an empty table.
    """
    if "N_companions" not in star_systems.colnames:
        return _empty_companions_table()

    n_comp = np.asarray(star_systems["N_companions"])
    if n_comp.size == 0:
        return _empty_companions_table()
    try:
        n_comp = np.nan_to_num(n_comp, nan=0.0).astype(np.int64)
    except (TypeError, ValueError):
        return _empty_companions_table()
    n_comp = np.maximum(n_comp, 0)
    n_total = int(n_comp.sum())
    if n_total <= 0:
        return _empty_companions_table()
    system_idx = np.repeat(np.arange(len(star_systems), dtype=np.int64), n_comp)
    return Table({"system_idx": system_idx})


def _sanitize_filename_part(value: str) -> str:
    """Normalize free text into a safe filename token."""
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", value.strip())
    cleaned = re.sub(r"_+", "_", cleaned).strip("._-")
    return cleaned[:120] or "run"


def _build_cluster_tables(
    req: ClusterRequest, iso_dir: str | None = None
) -> tuple[Table, Table | None]:
    req = normalize_cluster_request_for_web(req)
    _validate_cluster_request(req)
    ip = req.isochrone
    if req.mag_y_filter not in ip.filters or req.mag_x_filter not in ip.filters:
        raise ValueError("mag_y_filter and mag_x_filter must be included in isochrone.filters")

    iso = get_isochrone(ip, iso_dir)
    mult = _make_multiplicity(
        req.multiplicity,
        req.multiplicity_unresolved,
        req.multiplicity_resolved_dk,
    )
    imf_obj = _make_imf(req.imf, mult)
    imf_obj.rng = np.random.default_rng(req.seed)
    ifmr_obj = _make_ifmr(req.ifmr, req.seed)

    cluster = syn.ResolvedCluster(
        iso,
        imf_obj,
        req.cluster_mass,
        ifmr=ifmr_obj,
        verbose=False,
        seed=req.seed,
    )
    return cluster.star_systems, getattr(cluster, "companions", None)


def build_cluster_tables_fits_zip(req: ClusterRequest, iso_dir: str | None = None) -> bytes:
    """
    Build resolved cluster tables and return a ZIP with:
      - star_systems.fits
      - companions.fits (only when multiplicity is enabled and companions exist)
    """
    star_systems_tbl, companions_tbl = _build_cluster_tables(req, iso_dir)

    zip_buffer = io.BytesIO()
    with zipfile.ZipFile(zip_buffer, mode="w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("star_systems.fits", _table_to_fits_bytes(star_systems_tbl))
        if req.multiplicity != MultiplicityKind.none:
            if companions_tbl is None:
                companions_tbl = _fallback_companions_table_from_star_systems(star_systems_tbl)
            zf.writestr("companions.fits", _table_to_fits_bytes(companions_tbl))
    return zip_buffer.getvalue()


def build_cluster_tables_fits_batch_zip(
    batch_req: ClusterFitsBatchRequest, iso_dir: str | None = None
) -> bytes:
    """
    Build one ZIP containing all sweep variants as distinct table files.
    """
    zip_buffer = io.BytesIO()
    labels = batch_req.labels or [f"run_{i + 1}" for i in range(len(batch_req.requests))]

    with zipfile.ZipFile(zip_buffer, mode="w", compression=zipfile.ZIP_DEFLATED) as zf:
        for i, req in enumerate(batch_req.requests):
            star_systems_tbl, companions_tbl = _build_cluster_tables(req, iso_dir)
            tag = _sanitize_filename_part(labels[i] if i < len(labels) else f"run_{i + 1}")

            zf.writestr(
                f"star_systems__{tag}.fits",
                _table_to_fits_bytes(star_systems_tbl),
            )

            if req.multiplicity != MultiplicityKind.none:
                if companions_tbl is None:
                    companions_tbl = _fallback_companions_table_from_star_systems(star_systems_tbl)
                zf.writestr(
                    f"companions__{tag}.fits",
                    _table_to_fits_bytes(companions_tbl),
                )
    return zip_buffer.getvalue()


def build_cluster_response(req: ClusterRequest, iso_dir: str | None = None) -> ClusterResponse:
    req = normalize_cluster_request_for_web(req)
    _validate_cluster_request(req)
    ip = req.isochrone
    if req.mag_y_filter not in ip.filters or req.mag_x_filter not in ip.filters:
        raise ValueError("mag_y_filter and mag_x_filter must be included in isochrone.filters")

    mag_y_col = mag_column_for_filter(req.mag_y_filter)
    mag_x_col = mag_column_for_filter(req.mag_x_filter)

    iso = get_isochrone(ip, iso_dir)
    mult = _make_multiplicity(
        req.multiplicity,
        req.multiplicity_unresolved,
        req.multiplicity_resolved_dk,
    )
    imf_obj = _make_imf(req.imf, mult)
    imf_obj.rng = np.random.default_rng(req.seed)
    ifmr_obj = _make_ifmr(req.ifmr, req.seed)

    cluster = syn.ResolvedCluster(
        iso,
        imf_obj,
        req.cluster_mass,
        ifmr=ifmr_obj,
        verbose=False,
        seed=req.seed,
    )
    stars = cluster.star_systems
    companions = getattr(cluster, "companions", None)
    n_total = len(stars)
    if n_total <= req.max_stars:
        selected_idx = np.arange(n_total, dtype=np.int64)
        stars_sub = stars
        subsampled = False
    else:
        rng = np.random.default_rng(req.seed)
        selected_idx = rng.choice(n_total, size=req.max_stars, replace=False)
        selected_idx.sort()
        stars_sub = stars[selected_idx]
        subsampled = True
    data = _table_to_column_dict(stars_sub)
    companion_hist_data = _build_companion_hist_data(stars, stars_sub, selected_idx, companions)

    iso_payload = None
    if req.include_isochrone_cmd:
        iso_payload = _isochrone_cmd_points(
            iso, mag_y_col, mag_x_col, req.isochrone_cmd_max_points
        )

    unresolved_payload = None
    if req.include_unresolved_spectrum:
        iso_unres = _isochrone_for_unresolved_cluster(ip, iso)
        u_cl = syn.UnresolvedCluster(
            iso_unres,
            imf_obj,
            req.cluster_mass,
            wave_range=[req.unresolved_wave_min_A, req.unresolved_wave_max_A],
            verbose=False,
        )
        w = np.asarray(u_cl.wave_trim, dtype=float)
        f = np.asarray(u_cl.spec_trim, dtype=float)
        w, f = _subsample_spectrum_1d(w, f, req.unresolved_spectrum_max_points)
        unresolved_payload = {
            "wave_A": w.tolist(),
            "flux": _serialize_column(f),
            "flux_note": (
                "F_lambda at Earth from pysynphot (erg s^-1 cm^-2 A^-1 typical), "
                "summed over all systems in UnresolvedCluster"
            ),
            "n_systems_in_spectrum": int(len(u_cl.mass_all)),
        }

    return ClusterResponse(
        run_id=str(uuid.uuid4()),
        seed_used=req.seed,
        columns=list(data.keys()),
        data=data,
        n_stars_returned=len(stars_sub),
        n_stars_total=n_total,
        subsampled=subsampled,
        mag_y_col=mag_y_col,
        mag_x_col=mag_x_col,
        isochrone=iso_payload,
        unresolved_spectrum=unresolved_payload,
        companion_hist_data=companion_hist_data,
    )


def build_isochrone_cmd_only(body: IsochroneCmdRequest, iso_dir: str | None = None):
    body = normalize_isochrone_cmd_request_for_web(body)
    ip = body.isochrone
    if body.mag_y_filter not in ip.filters or body.mag_x_filter not in ip.filters:
        raise ValueError("mag filters must be in isochrone.filters")
    iso = get_isochrone(ip, iso_dir)
    mag_y_col = mag_column_for_filter(body.mag_y_filter)
    mag_x_col = mag_column_for_filter(body.mag_x_filter)
    return _isochrone_cmd_points(iso, mag_y_col, mag_x_col, body.max_points)


def build_cluster_notebook(req: ClusterRequest) -> bytes:
    """Build a Jupyter notebook with direct SPISEA calls for this run."""
    req = normalize_cluster_request_for_web(req)
    _validate_cluster_request(req)
    ip = req.isochrone
    is_cosmic = ip.evo_model == EvoModel.cosmic
    bse_dict_lines: list[str] = []
    if is_cosmic:
        cp = ip.cosmic_params or BSEDictParams()
        bse_dict_lines = [
            f"BSEDict = {cp.to_bse_dict()!r}\n",
            "\n",
        ]
        evo_expr = (
            "evolution.COSMIC(BSEDict=BSEDict, "
            f"keep_disrupted_companions={ip.cosmic_keep_disrupted_companions!r})"
        )
    else:
        evo_expr = {
            EvoModel.mistv1: "evolution.MISTv1()",
            EvoModel.merged_baraffe_pisa_ekstrom_parsec: (
                "evolution.MergedBaraffePisaEkstromParsec()"
            ),
            EvoModel.merged_pisa_ekstrom_parsec: "evolution.MergedPisaEkstromParsec()",
        }[ip.evo_model]
    red_expr = {
        RedLaw.nishiyama09: "reddening.RedLawNishiyama09()",
        RedLaw.cardelli: "reddening.RedLawCardelli()",
        RedLaw.schlafly16: "reddening.RedLawSchlafly16()",
        RedLaw.hosek18b: "reddening.RedLawHosek18b()",
    }[ip.red_law]
    atm_expr = {
        AtmFunc.merged: "atm.get_merged_atmosphere",
        AtmFunc.merged_bb_supplement: "atm.get_merged_atmosphere_w_bb_supplement",
        AtmFunc.castelli: "atm.get_castelli_atmosphere",
        AtmFunc.phoenixv16: "atm.get_phoenixv16_atmosphere",
        AtmFunc.btsettl_2015: "atm.get_BTSettl_2015_atmosphere",
    }[ip.atm_func]

    mult_code = "None"
    if req.multiplicity == MultiplicityKind.unresolved_lu13:
        mp = req.multiplicity_unresolved or MultiplicityUnresolvedParams()
        mult_code = (
            "multiplicity.MultiplicityUnresolved(\n"
            f"    MF_amp={mp.mf_amp!r}, MF_power={mp.mf_power!r},\n"
            f"    CSF_amp={mp.csf_amp!r}, CSF_power={mp.csf_power!r}, CSF_max={mp.csf_max!r},\n"
            f"    q_power={mp.q_power!r}, q_min={mp.q_min!r}, companion_max={mp.companion_max!r}\n"
            ")"
        )
    elif req.multiplicity == MultiplicityKind.resolved_dk:
        mp = req.multiplicity_resolved_dk or MultiplicityResolvedDKParams()
        mult_code = (
            "multiplicity.MultiplicityResolvedDK(\n"
            f"    a_amp={mp.a_amp!r}, a_break={mp.a_break!r},\n"
            f"    a_slope1={mp.a_slope1!r}, a_slope2={mp.a_slope2!r},\n"
            f"    a_std_slope={mp.a_std_slope!r}, a_std_intercept={mp.a_std_intercept!r},\n"
            f"    MF_amp={mp.mf_amp!r}, MF_power={mp.mf_power!r},\n"
            f"    CSF_amp={mp.csf_amp!r}, CSF_power={mp.csf_power!r}, CSF_max={mp.csf_max!r},\n"
            f"    q_power={mp.q_power!r}, q_min={mp.q_min!r}, companion_max={mp.companion_max!r}\n"
            ")"
        )
    elif req.multiplicity == MultiplicityKind.moedi_stefano:
        mult_code = "multiplicity.Multiplicity_MoeDiStefano()"

    if req.imf.mass_limits and req.imf.powers:
        lim = req.imf.mass_limits
        powv = req.imf.powers
    else:
        lim_arr, pow_arr = _default_imf_segments(req.imf.preset)
        lim = [float(x) if np.isfinite(x) else np.inf for x in lim_arr.tolist()]
        powv = [float(x) for x in pow_arr.tolist()]

    ifmr_code = "None"
    if req.ifmr == IfmrKind.raithel18:
        ifmr_code = f"ifmr.IFMR_Raithel18(seed={req.seed!r})"
    elif req.ifmr == IfmrKind.spera15:
        ifmr_code = f"ifmr.IFMR_Spera15(seed={req.seed!r})"
    elif req.ifmr == IfmrKind.n20_sukhbold:
        ifmr_code = f"ifmr.IFMR_N20_Sukhbold(seed={req.seed!r})"

    if is_cosmic:
        iso_lines = [
            "# COSMIC uses IsochronePhotExternalEvolution (binaries evolved per-cluster)\n",
            "iso = syn.IsochronePhotExternalEvolution(\n",
            f"    {ip.log_age!r},\n",
            f"    {ip.aks!r},\n",
            f"    {ip.distance!r},\n",
            f"    metallicity={ip.metallicity!r},\n",
            "    evo_model=evo_model,\n",
            "    atm_func=atm_func,\n",
            "    red_law=red_law,\n",
            f"    filters={ip.filters!r},\n",
            f"    mass_sampling={int(ip.mass_sampling)!r},\n",
            "    atm_grid_dir='atm_cosmic/',\n",
            ")\n",
        ]
    else:
        iso_lines = [
            "iso = syn.IsochronePhot(\n",
            f"    {ip.log_age!r},\n",
            f"    {ip.aks!r},\n",
            f"    {ip.distance!r},\n",
            f"    metallicity={ip.metallicity!r},\n",
            "    evo_model=evo_model,\n",
            "    atm_func=atm_func,\n",
            "    red_law=red_law,\n",
            f"    filters={ip.filters!r},\n",
            f"    mass_sampling={int(ip.mass_sampling)!r},\n",
            "    verbose=False,\n",
            ")\n",
        ]

    setup_source = (
        [
            f"seed = {req.seed!r}\n",
            "\n",
        ]
        + bse_dict_lines
        + [
            f"evo_model = {evo_expr}\n",
            f"red_law = {red_expr}\n",
            f"atm_func = {atm_expr}\n",
            "\n",
            f"mult_obj = {mult_code}\n",
            f"ifmr_obj = {ifmr_code}\n",
            "\n",
            f"limits = np.array({repr(lim)}, dtype=float)\n",
            f"powers = np.array({repr(powv)}, dtype=float)\n",
            "\n",
            "imf_obj = imf.IMF_broken_powerlaw(limits, powers, multiplicity=mult_obj)\n",
            "imf_obj.rng = np.random.default_rng(seed)\n",
            "\n",
        ]
        + iso_lines
        + [
            "\n",
            "cluster = syn.ResolvedCluster(\n",
            "    iso,\n",
            "    imf_obj,\n",
            f"    {req.cluster_mass!r},\n",
            "    ifmr=ifmr_obj,\n",
            "    verbose=False,\n",
            "    seed=seed,\n",
            ")\n",
            "stars = cluster.star_systems\n",
            'print("systems returned:", len(stars))\n',
        ]
    )

    nb = {
        "cells": [
            {
                "cell_type": "markdown",
                "metadata": {},
                "source": [
                    "# SPISEA Cluster Run Notebook\n",
                    "\n",
                    "This notebook mirrors the SPISEA quick-start style using your selected web inputs.\n",
                ],
            },
            {
                "cell_type": "code",
                "execution_count": None,
                "metadata": {},
                "outputs": [],
                "source": [
                    "import numpy as np\n",
                    "import matplotlib.pyplot as plt\n",
                    "from spisea import synthetic as syn\n",
                    "from spisea import evolution, reddening, ifmr\n",
                    "from spisea import atmospheres as atm\n",
                    "from spisea.imf import imf, multiplicity\n",
                ],
            },
            {
                "cell_type": "code",
                "execution_count": None,
                "metadata": {},
                "outputs": [],
                "source": setup_source,
            },
            {
                "cell_type": "code",
                "execution_count": None,
                "metadata": {},
                "outputs": [],
                "source": [
                    "# Plot CMD from SPISEA star_systems table\n",
                    f"mag_y_col = \"m_\" + syn.get_filter_col_name({req.mag_y_filter!r})\n",
                    f"mag_x_col = \"m_\" + syn.get_filter_col_name({req.mag_x_filter!r})\n",
                    "\n",
                    "data = {c: np.asarray(stars[c]) for c in stars.colnames}\n",
                    "\n",
                    "y = np.asarray(data[mag_y_col], dtype=float)\n",
                    "xmag = np.asarray(data[mag_x_col], dtype=float)\n",
                    "color = y - xmag\n",
                    "\n",
                    "fig, ax = plt.subplots(figsize=(7, 6))\n",
                    "if \"isMultiple\" in data:\n",
                    "    mult = np.asarray(data[\"isMultiple\"], dtype=bool)\n",
                    "    sc = ax.scatter(color, y, c=mult.astype(int), s=6, alpha=0.7, cmap=\"coolwarm\")\n",
                    "    cbar = fig.colorbar(sc, ax=ax)\n",
                    "    cbar.set_label(\"Binarity (0 single, 1 multiple)\")\n",
                    "else:\n",
                    "    ax.scatter(color, y, s=6, alpha=0.7)\n",
                    "\n",
                    f"if {req.include_isochrone_cmd!r}:\n",
                    "    iso_tbl = iso.points\n",
                    "    yy = np.asarray(iso_tbl[mag_y_col], dtype=float)\n",
                    "    xx = np.asarray(iso_tbl[mag_x_col], dtype=float)\n",
                    "    ax.plot(yy - xx, yy, lw=2)\n",
                    "\n",
                    "ax.set_xlabel(f\"{mag_y_col} - {mag_x_col} (mag)\")\n",
                    "ax.set_ylabel(f\"{mag_y_col} (mag)\")\n",
                    "ax.set_title(\"Color-Magnitude Diagram\")\n",
                    "ax.invert_yaxis()\n",
                    "ax.grid(alpha=0.25)\n",
                    "plt.show()\n",
                ],
            },
            {
                "cell_type": "code",
                "execution_count": None,
                "metadata": {},
                "outputs": [],
                "source": [
                    "# Luminosity function: dN / dlog10(L)\n",
                    "if \"L\" in data:\n",
                    "    L = np.asarray(data[\"L\"], dtype=float)\n",
                    "    good = np.isfinite(L) & (L > 0)\n",
                    "    logL = np.log10(L[good])\n",
                    "    if logL.size > 0:\n",
                    "        bins = 40\n",
                    "        counts, edges = np.histogram(logL, bins=bins)\n",
                    "        width = np.diff(edges)\n",
                    "        mids = 0.5 * (edges[:-1] + edges[1:])\n",
                    "        ylf = counts / width\n",
                    "        plt.figure(figsize=(7, 4))\n",
                    "        plt.bar(mids, ylf, width=width, align=\"center\")\n",
                    "        plt.xlabel(\"log10(L / Lsun)\")\n",
                    "        plt.ylabel(\"dN / dlog10(L)\")\n",
                    "        plt.title(\"Luminosity Function\")\n",
                    "        plt.grid(alpha=0.25)\n",
                    "        plt.show()\n",
                    "    else:\n",
                    "        print(\"No finite luminosity values found.\")\n",
                    "else:\n",
                    "    print(\"No 'L' column present generated cluster.\")\n",
                ],
            },
            {
                "cell_type": "code",
                "execution_count": None,
                "metadata": {},
                "outputs": [],
                "source": [
                    "# Mass function: dN / dlog10(M)\n",
                    "if \"mass\" in data:\n",
                    "    M = np.asarray(data[\"mass\"], dtype=float)\n",
                    "    good = np.isfinite(M) & (M > 0)\n",
                    "    logM = np.log10(M[good])\n",
                    "    if logM.size > 0:\n",
                    "        bins = 40\n",
                    "        counts, edges = np.histogram(logM, bins=bins)\n",
                    "        width = np.diff(edges)\n",
                    "        mids = 0.5 * (edges[:-1] + edges[1:])\n",
                    "        ymf = counts / width\n",
                    "        plt.figure(figsize=(7, 4))\n",
                    "        plt.bar(mids, ymf, width=width, align=\"center\")\n",
                    "        plt.xlabel(\"log10(M / Msun)\")\n",
                    "        plt.ylabel(\"dN / dlog10(M)\")\n",
                    "        plt.title(\"Mass Function\")\n",
                    "        plt.grid(alpha=0.25)\n",
                    "        plt.show()\n",
                    "    else:\n",
                    "        print(\"No finite mass values found.\")\n",
                    "else:\n",
                    "    print(\"No 'mass' column present in generated cluster.\")\n",
                ],
            },
            {
                "cell_type": "code",
                "execution_count": None,
                "metadata": {},
                "outputs": [],
                "source": [
                    "# Unresolved cluster spectrum (if requested)\n",
                    f"if {req.include_unresolved_spectrum!r}:\n",
                    "    iso_for_unres = iso if getattr(iso, \"spec_list\", None) else syn.Isochrone(\n",
                    f"        {ip.log_age!r},\n",
                    f"        {ip.aks!r},\n",
                    f"        {ip.distance!r},\n",
                    f"        metallicity={ip.metallicity!r},\n",
                    "        evo_model=evo_model,\n",
                    "        atm_func=atm_func,\n",
                    "        red_law=red_law,\n",
                    f"        mass_sampling={int(ip.mass_sampling)!r},\n",
                    "        wave_range=[3000, 52000],\n",
                    "        rebin=True,\n",
                    "        verbose=False,\n",
                    "    )\n",
                    "    u_cl = syn.UnresolvedCluster(\n",
                    "        iso_for_unres,\n",
                    "        imf_obj,\n",
                    f"        {req.cluster_mass!r},\n",
                    f"        wave_range={[req.unresolved_wave_min_A, req.unresolved_wave_max_A]!r},\n",
                    "        verbose=False,\n",
                    "    )\n",
                    "    wave = np.asarray(u_cl.wave_trim, dtype=float)\n",
                    "    flux = np.asarray(u_cl.spec_trim, dtype=float)\n",
                    "    good = np.isfinite(wave) & np.isfinite(flux)\n",
                    "    wave = wave[good]\n",
                    "    flux = flux[good]\n",
                    "    if wave.size > 0:\n",
                    "        plt.figure(figsize=(8, 4))\n",
                    "        plt.plot(wave, flux, lw=1)\n",
                    "        plt.xlabel(\"Wavelength (Angstrom)\")\n",
                    "        plt.ylabel(\"Flux at Earth\")\n",
                    "        plt.title(\"Unresolved Cluster Spectrum\")\n",
                    "        if np.all(flux > 0):\n",
                    "            plt.yscale(\"log\")\n",
                    "        plt.grid(alpha=0.25)\n",
                    "        plt.show()\n",
                    "    else:\n",
                    "        print(\"No finite spectrum points found.\")\n",
                    "else:\n",
                    "    print(\"Unresolved spectrum not selected in cluster config.\")\n",
                ],
            },
        ],
        "metadata": {
            "kernelspec": {
                "display_name": "Python 3",
                "language": "python",
                "name": "python3",
            },
            "language_info": {"name": "python"},
        },
        "nbformat": 4,
        "nbformat_minor": 5,
    }
    return json.dumps(nb, indent=2).encode("utf-8")


def _spisea_filt_func_dir() -> str | None:
    env = os.environ.get("SPISEA_FILT_FUNC")
    if env and os.path.isdir(env):
        return os.path.normpath(env)

    base = os.path.dirname(spisea.__file__)
    candidates = [
        os.path.normpath(os.path.join(base, "filt_func")),
        os.path.normpath(os.path.join(base, "..", "filt_func")),
        os.path.normpath(os.path.join(base, "..", "..", "filt_func")),
        os.path.normpath(os.path.join(base, "..", "..", "..", "filt_func")),
    ]
    for cand in candidates:
        if os.path.isdir(cand):
            return cand
    return None


def _parse_get_obs_str_dictionary() -> list[str]:
    """
    Extract the hard-coded filt_list mapping in synthetic.get_obs_str.

    These strings are known-good SPISEA obs_strings used throughout the package.
    """
    path = syn.__file__
    try:
        text = open(path, "r", encoding="utf-8").read()
    except OSError:
        return []

    m = re.search(r"filt_list\s*=\s*\{", text)
    if not m:
        return []
    start = m.end() - 1
    depth = 0
    end = None
    for i in range(start, len(text)):
        ch = text[i]
        if ch == "{":
            depth += 1
        elif ch == "}":
            depth -= 1
            if depth == 0:
                end = i + 1
                break
    if end is None:
        return []
    dict_literal = text[start:end]
    try:
        filt_list = ast.literal_eval(dict_literal)
    except Exception:
        return []
    out = sorted({str(v) for v in filt_list.values() if isinstance(v, str)})
    return out


def _folder_to_obs_prefix(folder: str) -> str:
    f = folder.strip()
    mapping = {
        "Johnson_Glass": "jg",
        "CTIO_OSIRIS": "ctio_osiris",
    }
    if f in mapping:
        return mapping[f]
    return f.lower()


def _discover_spisea_filt_func_filters(filt_dir: str) -> list[str]:
    obs: set[str] = set()
    skip_dirs = {
        "decam",
        "ps1",
        "gaia",
        "roman",
        "__pycache__",
    }

    decam_tbl = os.path.join(filt_dir, "decam", "DECam_filters.txt")
    if os.path.isfile(decam_tbl):
        try:
            t = Table.read(decam_tbl, format="ascii")
            for c in t.colnames:
                if c.lower() in ("wavelength", "wave", "lambda"):
                    continue
                obs.add(f"decam,{c}")
        except Exception:
            pass

    ps1_tbl = os.path.join(filt_dir, "ps1", "PS1_filters.txt")
    if os.path.isfile(ps1_tbl):
        try:
            t = Table.read(ps1_tbl, format="ascii")
            for c in t.colnames:
                cl = c.lower()
                if cl in ("wave", "wavelength", "lambda", "col1", "col2"):
                    continue
                obs.add(f"ps1,{c}")
        except Exception:
            pass

    for gaia_ver in ("dr2_rev", "edr3"):
        gp = os.path.join(filt_dir, "gaia", gaia_ver, "Gaia_passbands.txt")
        if not os.path.isfile(gp):
            continue
        try:
            t = Table.read(gp, format="ascii")
            for c in t.colnames:
                cl = c.lower()
                if cl in ("lambda", "lam", "wave", "wavelength", "col1", "col2"):
                    continue
                obs.add(f"gaia,{gaia_ver},{c}")
        except Exception:
            continue

    for entry in os.scandir(filt_dir):
        if not entry.is_dir():
            continue
        name = entry.name
        if name in skip_dirs or name.startswith("."):
            continue

        sub = entry.path
        prefix = _folder_to_obs_prefix(name)

        if name.lower() == "vista":
            for p in glob.glob(os.path.join(sub, "VISTA_Filters_at80K_forETC_*.dat")):
                base = os.path.basename(p)
                prefix_v = "VISTA_Filters_at80K_forETC_"
                if base.startswith(prefix_v) and base.endswith(".dat"):
                    stem = base[len(prefix_v) : -len(".dat")]
                    if stem:
                        obs.add(f"{prefix},{stem}")
            continue

        for pat in ("*.dat", "*.txt"):
            for p in glob.glob(os.path.join(sub, pat)):
                base = os.path.basename(p)
                stem, ext = os.path.splitext(base)
                if not stem or stem.lower() in ("readme", "read_me"):
                    continue
                obs.add(f"{prefix},{stem}")

    return sorted(obs)


def _pysyn_cdbs_roots() -> list[str]:
    roots: list[str] = []
    for env in ("PYSYN_CDBS", "CDBS", "THP_COMP"):
        v = os.environ.get(env)
        if v:
            roots.append(os.path.expanduser(v))
    try:
        import pysynphot.locations as loc  # type: ignore

        roots.append(loc.rootdir)
    except Exception:
        pass
    out: list[str] = []
    for r in roots:
        r = os.path.normpath(r)
        if r and os.path.isdir(r) and r not in out:
            out.append(r)
    return out


def _discover_pysynphot_component_throughputs(
    cdbs_root: str, max_files: int | None = None
) -> list[str]:
    """
    Enumerate likely throughput component tables in CDBS.

    SPISEA falls back to ``pysynphot.ObsBandpass(name)`` for names not matching
    its custom filter prefixes; those names are typically CDBS throughput
    filenames (often ``*.fits``) living under ``mtab/`` or ``comp/``.
    """
    names: set[str] = set()
    if max_files is None:
        try:
            max_files = int(os.environ.get("SPISEA_WEB_CDBS_FILTER_MAX", "20000"))
        except ValueError:
            max_files = 20000

    n = 0
    for sub in ("mtab", "comp"):
        base = os.path.join(cdbs_root, sub)
        if not os.path.isdir(base):
            continue
        for root, _dirs, files in os.walk(base):
            for fn in files:
                if n >= max_files:
                    return sorted(names)
                if not fn.endswith((".fits", ".FIT", ".fits.gz")):
                    continue
                if "crreject" in fn.lower():
                    continue
                names.add(fn)
                n += 1
    return sorted(names)


def curated_filters() -> list[str]:
    """
    Filters offered in the web UI.

    Includes:
    - SPISEA ``filt_func`` files (when installed next to ``spisea/``)
    - SPISEA ``synthetic.get_obs_str`` built-in mapping
    - A best-effort list of CDBS throughput tables for ``ObsBandpass`` fallback
      (requires a local CDBS tree / ``PYSYN_CDBS``).
    """
    global _META_FILTERS_CACHE
    if _META_FILTERS_CACHE is not None:
        return list(_META_FILTERS_CACHE)

    obs: set[str] = set()

    for s in _parse_get_obs_str_dictionary():
        obs.add(s)

    fd = _spisea_filt_func_dir()
    if fd:
        for s in _discover_spisea_filt_func_filters(fd):
            obs.add(s)

    for root in _pysyn_cdbs_roots():
        try:
            for s in _discover_pysynphot_component_throughputs(root):
                obs.add(normalize_web_filter_obs_string(s))
        except OSError:
            continue

    _META_FILTERS_CACHE = sorted(obs)
    return list(_META_FILTERS_CACHE)
