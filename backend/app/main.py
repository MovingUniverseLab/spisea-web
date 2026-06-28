"""FastAPI entrypoint for the SPISEA cluster CMD explorer."""

from __future__ import annotations

import asyncio
import functools
import os
from concurrent.futures import ThreadPoolExecutor

from fastapi import FastAPI, HTTPException, Query
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import Response
from fastapi.staticfiles import StaticFiles

from app.bridge import (
    build_cluster_notebook,
    build_cluster_response,
    build_cluster_tables_fits_batch_zip,
    build_cluster_tables_fits_zip,
    build_isochrone_cmd_only,
    curated_filters,
)
from app.models import (
    ClusterFitsBatchRequest,
    ClusterRequest,
    ClusterResponse,
    EvoModel,
    IsochroneCmdRequest,
    MetaResponse,
)

_executor = ThreadPoolExecutor(max_workers=2)
_COSMIC_TIMEOUT_SEC = 900.0

app = FastAPI(title="SPISEA Web", version="0.1.0")

app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
)


async def _run_cpu_bound(fn, timeout_sec: float):
    loop = asyncio.get_running_loop()
    try:
        return await asyncio.wait_for(
            loop.run_in_executor(_executor, fn),
            timeout=timeout_sec,
        )
    except asyncio.TimeoutError:
        raise HTTPException(status_code=504, detail="Request timed out")


def _cluster_timeout_sec(req: ClusterRequest) -> float:
    """COSMIC binary evolution can be slow; always allow it 15 minutes."""
    if req.isochrone.evo_model == EvoModel.cosmic:
        return max(req.timeout_sec, _COSMIC_TIMEOUT_SEC)
    return req.timeout_sec


@app.get("/api/meta", response_model=MetaResponse)
def get_meta():
    from app.models import AtmFunc, EvoModel, IfmrKind, ImfPreset, MultiplicityKind, RedLaw

    return MetaResponse(
        filters=curated_filters(),
        imf_presets=[p.value for p in ImfPreset],
        multiplicity_kinds=[m.value for m in MultiplicityKind],
        evo_models=[e.value for e in EvoModel],
        red_laws=[r.value for r in RedLaw],
        atm_funcs=[a.value for a in AtmFunc],
        ifmr_kinds=[i.value for i in IfmrKind],
    )


@app.post("/api/cluster", response_model=ClusterResponse)
async def post_cluster(req: ClusterRequest):
    fn = functools.partial(build_cluster_response, req, None)
    try:
        return await _run_cpu_bound(fn, _cluster_timeout_sec(req))
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except Exception as exc:  # pragma: no cover - passthrough for runtime debugging
        raise HTTPException(status_code=500, detail=f"{type(exc).__name__}: {exc}") from exc


@app.post("/api/cluster-fits")
async def post_cluster_fits(req: ClusterRequest):
    fn = functools.partial(build_cluster_tables_fits_zip, req, None)
    try:
        payload = await _run_cpu_bound(fn, _cluster_timeout_sec(req))
        return Response(
            content=payload,
            media_type="application/zip",
            headers={
                "Content-Disposition": 'attachment; filename="spisea_cluster_tables.zip"'
            },
        )
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except Exception as exc:  # pragma: no cover - passthrough for runtime debugging
        raise HTTPException(status_code=500, detail=f"{type(exc).__name__}: {exc}") from exc


@app.post("/api/cluster-fits-batch")
async def post_cluster_fits_batch(req: ClusterFitsBatchRequest):
    timeout_sec = max((_cluster_timeout_sec(r) for r in req.requests), default=120.0)
    fn = functools.partial(build_cluster_tables_fits_batch_zip, req, None)
    try:
        payload = await _run_cpu_bound(fn, timeout_sec)
        return Response(
            content=payload,
            media_type="application/zip",
            headers={
                "Content-Disposition": 'attachment; filename="spisea_cluster_tables_grid.zip"'
            },
        )
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except Exception as exc:  # pragma: no cover - passthrough for runtime debugging
        raise HTTPException(status_code=500, detail=f"{type(exc).__name__}: {exc}") from exc


@app.post("/api/cluster-notebook")
async def post_cluster_notebook(req: ClusterRequest):
    try:
        payload = build_cluster_notebook(req)
        return Response(
            content=payload,
            media_type="application/x-ipynb+json",
            headers={"Content-Disposition": 'attachment; filename="spisea_cluster_notebook.ipynb"'},
        )
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except Exception as exc:  # pragma: no cover - passthrough for runtime debugging
        raise HTTPException(status_code=500, detail=f"{type(exc).__name__}: {exc}") from exc


@app.post("/api/isochrone-cmd")
async def post_isochrone_cmd(
    body: IsochroneCmdRequest,
    timeout_sec: float = Query(120.0, ge=5.0, le=600.0),
):
    fn = functools.partial(build_isochrone_cmd_only, body, None)
    try:
        return await _run_cpu_bound(fn, timeout_sec)
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except Exception as exc:  # pragma: no cover - passthrough for runtime debugging
        raise HTTPException(status_code=500, detail=f"{type(exc).__name__}: {exc}") from exc


# Serve the built frontend (production). Mounted last so it does not shadow the
# /api/* routes registered above. ``html=True`` makes "/" return index.html.
_static_dir = os.environ.get("SPISEA_WEB_STATIC_DIR", "/app/static")
if os.path.isdir(_static_dir):
    app.mount("/", StaticFiles(directory=_static_dir, html=True), name="static")
