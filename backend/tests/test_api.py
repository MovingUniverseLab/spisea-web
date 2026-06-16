"""API tests for the SPISEA web backend.

Requires: pip install -r web/backend/requirements.txt
(or pip install -e ".[web]" and httpx pytest).
"""

import os

import pytest

pytest.importorskip("fastapi")

import spisea
from starlette.testclient import TestClient

from app.bridge import clear_isochrone_cache


@pytest.fixture
def iso_dir():
    return os.path.join(os.path.dirname(spisea.__file__), "tests", "isochrones")


@pytest.fixture
def client(monkeypatch, iso_dir):
    monkeypatch.setenv("SPISEA_WEB_ISO_DIR", iso_dir)
    clear_isochrone_cache()
    from app.main import app

    return TestClient(app)


def test_meta(client):
    r = client.get("/api/meta")
    assert r.status_code == 200
    body = r.json()
    assert "filters" in body
    assert "nirc2,J" in body["filters"]
    assert "kroupa_2001" in body["imf_presets"]


def test_cluster_small(client):
    payload = {
        "isochrone": {
            "log_age": 6.7,
            "aks": 2.4,
            "distance": 4000.0,
            "metallicity": 0.0,
            "mass_sampling": 5,
            "filters": ["nirc2,J", "nirc2,Kp"],
            "evo_model": "merged_baraffe_pisa_ekstrom_parsec",
            "red_law": "nishiyama09",
        },
        "imf": {"preset": "kroupa_2001"},
        "multiplicity": "none",
        "cluster_mass": 5000.0,
        "ifmr": "none",
        "seed": 123,
        "max_stars": 8000,
        "include_isochrone_cmd": True,
        "mag_y_filter": "nirc2,J",
        "mag_x_filter": "nirc2,Kp",
        "timeout_sec": 300.0,
    }
    r = client.post("/api/cluster", json=payload)
    if r.status_code != 200:
        pytest.fail(r.text)
    body = r.json()
    assert body["n_stars_returned"] > 0
    assert "m_nirc2_J" in body["data"]
    assert body["isochrone"] is not None
    assert len(body["isochrone"]["color"]) > 0


def test_meta_includes_cosmic(client):
    r = client.get("/api/meta")
    assert r.status_code == 200
    body = r.json()
    assert "cosmic" in body["evo_models"]
    assert "merged_bb_supplement" in body["atm_funcs"]


def _cosmic_payload(**overrides):
    payload = {
        "isochrone": {
            "log_age": 10.0,
            "aks": 0.0,
            "distance": 4000.0,
            "metallicity": 0.0,
            "mass_sampling": 3,
            "filters": ["ubv,V", "ubv,R"],
            "evo_model": "cosmic",
            "red_law": "cardelli",
            "atm_func": "merged_bb_supplement",
            "cosmic_params": {"sigma": 200.0},
        },
        "imf": {"preset": "kroupa_2001"},
        "multiplicity": "resolved_dk",
        "cluster_mass": 5000.0,
        "mag_y_filter": "ubv,V",
        "mag_x_filter": "ubv,R",
        "timeout_sec": 300.0,
    }
    payload.update(overrides)
    return payload


def test_cosmic_requires_multiplicity(client):
    r = client.post("/api/cluster", json=_cosmic_payload(multiplicity="none"))
    assert r.status_code == 400
    assert "multiplicity" in r.json()["detail"].lower()


def test_cosmic_rejects_unresolved_spectrum(client):
    r = client.post(
        "/api/cluster", json=_cosmic_payload(include_unresolved_spectrum=True)
    )
    assert r.status_code == 400
    assert "unresolved" in r.json()["detail"].lower()


def test_cosmic_notebook_uses_external_evolution(client):
    r = client.post("/api/cluster-notebook", json=_cosmic_payload())
    assert r.status_code == 200
    text = r.content.decode("utf-8")
    assert "IsochronePhotExternalEvolution" in text
    assert "evolution.COSMIC(BSEDict=BSEDict" in text
    assert "'sigma': 200.0" in text
    assert "'maltsev_mode': 0" in text


def test_cosmic_timeout_uses_15_minute_floor():
    from app.main import _cluster_timeout_sec
    from app.models import ClusterRequest

    req = ClusterRequest(**_cosmic_payload(timeout_sec=120.0))
    assert _cluster_timeout_sec(req) == 900.0


def test_cluster_validation_bad_filter(client):
    payload = {
        "isochrone": {
            "log_age": 6.7,
            "aks": 0.0,
            "distance": 4000.0,
            "metallicity": 0.0,
            "mass_sampling": 5,
            "filters": ["nirc2,J", "nirc2,Kp"],
            "evo_model": "merged_baraffe_pisa_ekstrom_parsec",
            "red_law": "nishiyama09",
        },
        "imf": {"preset": "kroupa_2001"},
        "multiplicity": "none",
        "cluster_mass": 1000.0,
        "ifmr": "none",
        "seed": 1,
        "max_stars": 5000,
        "mag_y_filter": "nirc2,J",
        "mag_x_filter": "nirc2,H",
        "timeout_sec": 60.0,
    }
    r = client.post("/api/cluster", json=payload)
    assert r.status_code == 400


def test_cluster_unresolved_spectrum_optional(client):
    payload = {
        "isochrone": {
            "log_age": 6.7,
            "aks": 2.4,
            "distance": 4000.0,
            "metallicity": 0.0,
            "mass_sampling": 5,
            "filters": ["nirc2,J", "nirc2,Kp"],
            "evo_model": "merged_baraffe_pisa_ekstrom_parsec",
            "red_law": "nishiyama09",
        },
        "imf": {"preset": "kroupa_2001"},
        "multiplicity": "none",
        "cluster_mass": 3000.0,
        "ifmr": "none",
        "seed": 7,
        "max_stars": 5000,
        "mag_y_filter": "nirc2,J",
        "mag_x_filter": "nirc2,Kp",
        "timeout_sec": 300.0,
        "include_unresolved_spectrum": True,
        "unresolved_wave_min_A": 4000.0,
        "unresolved_wave_max_A": 8000.0,
        "unresolved_spectrum_max_points": 500,
    }
    r = client.post("/api/cluster", json=payload)
    if r.status_code != 200:
        pytest.fail(r.text)
    body = r.json()
    spec = body.get("unresolved_spectrum")
    assert spec is not None
    assert len(spec["wave_A"]) > 10
    assert len(spec["flux"]) == len(spec["wave_A"])


def test_cluster_fits_download(client):
    payload = {
        "isochrone": {
            "log_age": 6.7,
            "aks": 2.4,
            "distance": 4000.0,
            "metallicity": 0.0,
            "mass_sampling": 5,
            "filters": ["nirc2,J", "nirc2,Kp"],
            "evo_model": "merged_baraffe_pisa_ekstrom_parsec",
            "red_law": "nishiyama09",
        },
        "imf": {"preset": "kroupa_2001"},
        "multiplicity": "none",
        "cluster_mass": 1500.0,
        "ifmr": "none",
        "seed": 11,
        "max_stars": 2000,
        "mag_y_filter": "nirc2,J",
        "mag_x_filter": "nirc2,Kp",
        "timeout_sec": 300.0,
    }
    r = client.post("/api/cluster-fits", json=payload)
    assert r.status_code == 200
    assert r.headers.get("content-type", "").startswith("application/zip")
    assert len(r.content) > 500


def test_cluster_notebook_download(client):
    payload = {
        "isochrone": {
            "log_age": 6.7,
            "aks": 2.4,
            "distance": 4000.0,
            "metallicity": 0.0,
            "mass_sampling": 5,
            "filters": ["nirc2,J", "nirc2,Kp"],
            "evo_model": "merged_baraffe_pisa_ekstrom_parsec",
            "red_law": "nishiyama09",
        },
        "imf": {"preset": "kroupa_2001"},
        "multiplicity": "none",
        "cluster_mass": 1500.0,
        "ifmr": "none",
        "seed": 11,
        "max_stars": 2000,
        "mag_y_filter": "nirc2,J",
        "mag_x_filter": "nirc2,Kp",
        "timeout_sec": 300.0,
    }
    r = client.post("/api/cluster-notebook", json=payload)
    assert r.status_code == 200
    assert r.headers.get("content-type", "").startswith("application/x-ipynb+json")
    text = r.content.decode("utf-8")
    assert '"nbformat": 4' in text
    assert "syn.ResolvedCluster" in text
    assert "Mass Function" in text


def test_cluster_fits_no_companions_when_no_multiplicity(client):
    import io
    import zipfile

    payload = {
        "isochrone": {
            "log_age": 6.7,
            "aks": 2.4,
            "distance": 4000.0,
            "metallicity": 0.0,
            "mass_sampling": 5,
            "filters": ["nirc2,J", "nirc2,Kp"],
            "evo_model": "merged_baraffe_pisa_ekstrom_parsec",
            "red_law": "nishiyama09",
        },
        "imf": {"preset": "kroupa_2001"},
        "multiplicity": "none",
        "cluster_mass": 1500.0,
        "ifmr": "none",
        "seed": 5,
        "max_stars": 2000,
        "mag_y_filter": "nirc2,J",
        "mag_x_filter": "nirc2,Kp",
        "timeout_sec": 300.0,
    }
    r = client.post("/api/cluster-fits", json=payload)
    assert r.status_code == 200
    zf = zipfile.ZipFile(io.BytesIO(r.content), "r")
    names = set(zf.namelist())
    assert "star_systems.fits" in names
    assert "companions.fits" not in names


def test_cluster_fits_includes_companions_when_multiplicity_enabled(client):
    import io
    import zipfile

    payload = {
        "isochrone": {
            "log_age": 6.7,
            "aks": 2.4,
            "distance": 4000.0,
            "metallicity": 0.0,
            "mass_sampling": 5,
            "filters": ["nirc2,J", "nirc2,Kp"],
            "evo_model": "merged_baraffe_pisa_ekstrom_parsec",
            "red_law": "nishiyama09",
        },
        "imf": {"preset": "kroupa_2001"},
        "multiplicity": "unresolved_lu13",
        "cluster_mass": 5000.0,
        "ifmr": "none",
        "seed": 5,
        "max_stars": 2000,
        "mag_y_filter": "nirc2,J",
        "mag_x_filter": "nirc2,Kp",
        "timeout_sec": 300.0,
    }
    r = client.post("/api/cluster-fits", json=payload)
    assert r.status_code == 200
    zf = zipfile.ZipFile(io.BytesIO(r.content), "r")
    names = set(zf.namelist())
    assert "star_systems.fits" in names
    assert "companions.fits" in names


def test_cluster_fits_rebuilds_companion_system_idx_when_table_missing(client, monkeypatch):
    import io
    import zipfile
    from astropy.table import Table

    import app.bridge as bridge

    class FakeResolvedCluster:
        def __init__(self, *_args, **_kwargs):
            self.star_systems = Table(
                {
                    "mass": [1.0, 2.0, 3.0],
                    "N_companions": [2, 0, 1],
                }
            )
            self.companions = None

    monkeypatch.setattr(bridge.syn, "ResolvedCluster", FakeResolvedCluster)

    payload = {
        "isochrone": {
            "log_age": 6.7,
            "aks": 2.4,
            "distance": 4000.0,
            "metallicity": 0.0,
            "mass_sampling": 5,
            "filters": ["nirc2,J", "nirc2,Kp"],
            "evo_model": "merged_baraffe_pisa_ekstrom_parsec",
            "red_law": "nishiyama09",
        },
        "imf": {"preset": "kroupa_2001"},
        "multiplicity": "unresolved_lu13",
        "cluster_mass": 5000.0,
        "ifmr": "none",
        "seed": 5,
        "max_stars": 2000,
        "mag_y_filter": "nirc2,J",
        "mag_x_filter": "nirc2,Kp",
        "timeout_sec": 300.0,
    }
    r = client.post("/api/cluster-fits", json=payload)
    assert r.status_code == 200
    zf = zipfile.ZipFile(io.BytesIO(r.content), "r")
    names = set(zf.namelist())
    assert "star_systems.fits" in names
    assert "companions.fits" in names

    companions = Table.read(io.BytesIO(zf.read("companions.fits")), format="fits")
    assert "system_idx" in companions.colnames
    assert len(companions) == 3
    assert companions["system_idx"].tolist() == [0, 0, 2]


def test_cluster_fits_batch_download_uses_labelled_filenames(client):
    import io
    import zipfile

    payload = {
        "requests": [
            {
                "isochrone": {
                    "log_age": 6.7,
                    "aks": 2.4,
                    "distance": 4000.0,
                    "metallicity": 0.0,
                    "mass_sampling": 5,
                    "filters": ["nirc2,J", "nirc2,Kp"],
                    "evo_model": "merged_baraffe_pisa_ekstrom_parsec",
                    "red_law": "nishiyama09",
                },
                "imf": {"preset": "kroupa_2001"},
                "multiplicity": "none",
                "cluster_mass": 1500.0,
                "ifmr": "none",
                "seed": 11,
                "max_stars": 2000,
                "mag_y_filter": "nirc2,J",
                "mag_x_filter": "nirc2,Kp",
                "timeout_sec": 300.0,
            },
            {
                "isochrone": {
                    "log_age": 7.0,
                    "aks": 2.4,
                    "distance": 4000.0,
                    "metallicity": 0.0,
                    "mass_sampling": 5,
                    "filters": ["nirc2,J", "nirc2,Kp"],
                    "evo_model": "merged_baraffe_pisa_ekstrom_parsec",
                    "red_law": "nishiyama09",
                },
                "imf": {"preset": "kroupa_2001"},
                "multiplicity": "unresolved_lu13",
                "cluster_mass": 1500.0,
                "ifmr": "none",
                "seed": 12,
                "max_stars": 2000,
                "mag_y_filter": "nirc2,J",
                "mag_x_filter": "nirc2,Kp",
                "timeout_sec": 300.0,
            },
        ],
        "labels": ["log age=6.7", "log age=7.0"],
    }
    r = client.post("/api/cluster-fits-batch", json=payload)
    assert r.status_code == 200
    zf = zipfile.ZipFile(io.BytesIO(r.content), "r")
    names = set(zf.namelist())
    assert "star_systems__log_age_6.7.fits" in names
    assert "star_systems__log_age_7.0.fits" in names
    assert "companions__log_age_7.0.fits" in names


def test_cluster_omits_isochrone_by_default(client):
    payload = {
        "isochrone": {
            "log_age": 6.7,
            "aks": 2.4,
            "distance": 4000.0,
            "metallicity": 0.0,
            "mass_sampling": 5,
            "filters": ["nirc2,J", "nirc2,Kp"],
            "evo_model": "merged_baraffe_pisa_ekstrom_parsec",
            "red_law": "nishiyama09",
        },
        "imf": {"preset": "kroupa_2001"},
        "multiplicity": "none",
        "cluster_mass": 5000.0,
        "ifmr": "none",
        "seed": 123,
        "max_stars": 8000,
        "mag_y_filter": "nirc2,J",
        "mag_x_filter": "nirc2,Kp",
        "timeout_sec": 300.0,
    }
    r = client.post("/api/cluster", json=payload)
    assert r.status_code == 200
    assert r.json()["isochrone"] is None


def test_isochrone_cmd_endpoint(client):
    payload = {
        "isochrone": {
            "log_age": 6.7,
            "aks": 2.4,
            "distance": 4000.0,
            "metallicity": 0.0,
            "mass_sampling": 5,
            "filters": ["nirc2,J", "nirc2,Kp"],
            "evo_model": "merged_baraffe_pisa_ekstrom_parsec",
            "red_law": "nishiyama09",
        },
        "mag_y_filter": "nirc2,J",
        "mag_x_filter": "nirc2,Kp",
        "max_points": 200,
    }
    r = client.post("/api/isochrone-cmd?timeout_sec=300", json=payload)
    assert r.status_code == 200
    j = r.json()
    assert "color" in j and "mag" in j


def test_cluster_companion_hist_data_payload(client):
    payload = {
        "isochrone": {
            "log_age": 6.7,
            "aks": 2.4,
            "distance": 4000.0,
            "metallicity": 0.0,
            "mass_sampling": 5,
            "filters": ["nirc2,J", "nirc2,Kp"],
            "evo_model": "merged_baraffe_pisa_ekstrom_parsec",
            "red_law": "nishiyama09",
        },
        "imf": {"preset": "kroupa_2001"},
        "multiplicity": "unresolved_lu13",
        "cluster_mass": 4000.0,
        "ifmr": "none",
        "seed": 19,
        "max_stars": 3000,
        "mag_y_filter": "nirc2,J",
        "mag_x_filter": "nirc2,Kp",
        "timeout_sec": 300.0,
    }
    r = client.post("/api/cluster", json=payload)
    assert r.status_code == 200
    body = r.json()
    chd = body.get("companion_hist_data")
    assert chd is not None
    assert "system_mass" in chd
    assert "system_luminosity" in chd
    assert len(chd["system_mass"]) == body["n_stars_returned"]
    assert len(chd["system_luminosity"]) == body["n_stars_returned"]
    assert "companion_mass" in chd
    assert "companion_mass_current" in chd
    assert len(chd["companion_mass_current"]) == len(chd["companion_mass"])
    assert "companion_luminosity" in chd
