"""Pydantic request/response models for the cluster CMD API."""

from __future__ import annotations

from enum import Enum
from typing import Any

from pydantic import BaseModel, Field, model_validator


class EvoModel(str, Enum):
    mistv1 = "mistv1"
    merged_baraffe_pisa_ekstrom_parsec = "merged_baraffe_pisa_ekstrom_parsec"
    merged_pisa_ekstrom_parsec = "merged_pisa_ekstrom_parsec"


class RedLaw(str, Enum):
    nishiyama09 = "nishiyama09"
    cardelli = "cardelli"
    schlafly16 = "schlafly16"
    hosek18b = "hosek18b"


class AtmFunc(str, Enum):
    merged = "merged"
    castelli = "castelli"
    phoenixv16 = "phoenixv16"
    btsettl_2015 = "btsettl_2015"


class ImfPreset(str, Enum):
    kroupa_2001 = "kroupa_2001"
    salpeter1955 = "salpeter1955"
    miller_scalo_1979 = "miller_scalo_1979"
    kennicutt_1983 = "kennicutt_1983"
    weidner_kroupa_2004 = "weidner_kroupa_2004"
    custom_broken_powerlaw = "custom_broken_powerlaw"


class MultiplicityKind(str, Enum):
    none = "none"
    unresolved_lu13 = "unresolved_lu13"
    resolved_dk = "resolved_dk"
    moedi_stefano = "moedi_stefano"


class IfmrKind(str, Enum):
    none = "none"
    raithel18 = "raithel18"
    spera15 = "spera15"
    n20_sukhbold = "n20_sukhbold"


class MultiplicityUnresolvedParams(BaseModel):
    """Optional overrides for MultiplicityUnresolved (Lu+13 defaults)."""

    mf_amp: float = Field(default=0.44, ge=0.0, le=1.0)
    mf_power: float = Field(default=0.51)
    csf_amp: float = Field(default=0.50, ge=0.0)
    csf_power: float = Field(default=0.45)
    csf_max: float = Field(default=3.0, ge=0.1, le=20.0)
    q_power: float = Field(default=-0.4)
    q_min: float = Field(default=0.01, gt=0.0, lt=1.0)
    companion_max: bool = Field(default=False)


class MultiplicityResolvedDKParams(MultiplicityUnresolvedParams):
    """Optional overrides for MultiplicityResolvedDK."""

    a_amp: float = Field(default=379.79953034)
    a_break: float = Field(default=4.90441533)
    a_slope1: float = Field(default=-1.80171539)
    a_slope2: float = Field(default=4.23325571)
    a_std_slope: float = Field(default=1.19713084)
    a_std_intercept: float = Field(default=1.28974264)


class IsochroneParams(BaseModel):
    log_age: float = Field(..., description="log10(age in years)")
    aks: float = Field(..., ge=0.0, description="Total extinction A_Ks (mag)")
    distance: float = Field(..., gt=0.0, description="Distance in pc")
    metallicity: float = Field(default=0.0, description="[M/H]")
    mass_sampling: int = Field(default=5, ge=1, le=100)
    filters: list[str] = Field(
        ...,
        min_length=2,
        description="SPISEA filter strings, e.g. nirc2,J",
    )
    evo_model: EvoModel = Field(default=EvoModel.merged_baraffe_pisa_ekstrom_parsec)
    red_law: RedLaw = Field(default=RedLaw.nishiyama09)
    atm_func: AtmFunc = Field(default=AtmFunc.merged)


class ImfParams(BaseModel):
    preset: ImfPreset = Field(default=ImfPreset.kroupa_2001)
    mass_limits: list[float] | None = Field(
        default=None,
        description="Required for custom_broken_powerlaw; length N+1 for N segments",
    )
    powers: list[float] | None = Field(
        default=None,
        description="IMF exponents (including sign), length N for N segments",
    )

    @model_validator(mode="after")
    def _custom_segments(self) -> ImfParams:
        has_limits = bool(self.mass_limits)
        has_powers = bool(self.powers)
        if has_limits != has_powers:
            raise ValueError("mass_limits and powers must be provided together")
        if self.preset == ImfPreset.custom_broken_powerlaw and not (has_limits and has_powers):
            raise ValueError("mass_limits and powers are required for custom_broken_powerlaw")
        if has_limits and has_powers and len(self.mass_limits) != len(self.powers) + 1:
            raise ValueError("len(mass_limits) must be len(powers) + 1 for broken power law IMF")
        return self


class ClusterRequest(BaseModel):
    isochrone: IsochroneParams
    imf: ImfParams = Field(default_factory=ImfParams)
    multiplicity: MultiplicityKind = Field(default=MultiplicityKind.none)
    multiplicity_unresolved: MultiplicityUnresolvedParams | None = None
    multiplicity_resolved_dk: MultiplicityResolvedDKParams | None = None
    cluster_mass: float = Field(..., gt=0.0, le=1.0e8)
    ifmr: IfmrKind = Field(default=IfmrKind.none)
    seed: int | None = Field(default=None)
    max_stars: int = Field(
        default=50_000,
        ge=100,
        le=500_000,
        description="Random subsample cap on returned rows",
    )
    include_isochrone_cmd: bool = False
    isochrone_cmd_max_points: int = Field(default=500, ge=50, le=5000)
    mag_y_filter: str = Field(..., description="Filter string for CMD y-axis magnitude")
    mag_x_filter: str = Field(
        ...,
        description="Filter string for CMD color (y - x)",
    )
    timeout_sec: float = Field(default=120.0, ge=5.0, le=600.0)
    include_unresolved_spectrum: bool = Field(
        default=False,
        description="If true, also build UnresolvedCluster integrated spectrum (adds compute time)",
    )
    unresolved_wave_min_A: float = Field(
        default=3000.0,
        ge=1000.0,
        lt=100_000.0,
        description="Short wavelength bound (Angstroms) for unresolved spectrum",
    )
    unresolved_wave_max_A: float = Field(
        default=52000.0,
        gt=1000.0,
        le=100_000.0,
        description="Long wavelength bound (Angstroms) for unresolved spectrum",
    )
    unresolved_spectrum_max_points: int = Field(
        default=6000,
        ge=200,
        le=50_000,
        description="Max points returned along the spectrum (subsampled if needed)",
    )

    @model_validator(mode="after")
    def _unresolved_wave_order(self) -> "ClusterRequest":
        if self.unresolved_wave_min_A >= self.unresolved_wave_max_A:
            raise ValueError("unresolved_wave_min_A must be less than unresolved_wave_max_A")
        return self


class ClusterFitsBatchRequest(BaseModel):
    requests: list[ClusterRequest] = Field(..., min_length=1, max_length=200)
    labels: list[str] | None = None

    @model_validator(mode="after")
    def _labels_match(self) -> "ClusterFitsBatchRequest":
        if self.labels is not None and len(self.labels) != len(self.requests):
            raise ValueError("labels length must match requests length")
        return self


class ClusterResponse(BaseModel):
    run_id: str
    seed_used: int | None
    columns: list[str]
    data: dict[str, list[Any]]
    n_stars_returned: int
    n_stars_total: int
    subsampled: bool
    mag_y_col: str
    mag_x_col: str
    isochrone: dict[str, list[float]] | None = None
    unresolved_spectrum: dict[str, Any] | None = Field(
        default=None,
        description="Integrated unresolved cluster spectrum (wave_A, flux, units)",
    )
    companion_hist_data: dict[str, list[Any]] | None = Field(
        default=None,
        description=(
            "Optional companion-aware histogram payload for the web app "
            "(subsample-aligned system/companion mass and luminosity fields)."
        ),
    )


class IsochroneCmdRequest(BaseModel):
    isochrone: IsochroneParams
    mag_y_filter: str
    mag_x_filter: str
    max_points: int = Field(default=500, ge=50, le=5000)


class MetaResponse(BaseModel):
    filters: list[str]
    imf_presets: list[str]
    multiplicity_kinds: list[str]
    evo_models: list[str]
    red_laws: list[str]
    atm_funcs: list[str]
    ifmr_kinds: list[str]
