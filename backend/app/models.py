"""Pydantic request/response models for the cluster CMD API."""

from __future__ import annotations

from enum import Enum
from typing import Any

from pydantic import BaseModel, Field, model_validator


class EvoModel(str, Enum):
    mistv1 = "mistv1"
    merged_baraffe_pisa_ekstrom_parsec = "merged_baraffe_pisa_ekstrom_parsec"
    merged_pisa_ekstrom_parsec = "merged_pisa_ekstrom_parsec"
    cosmic = "cosmic"


class RedLaw(str, Enum):
    nishiyama09 = "nishiyama09"
    cardelli = "cardelli"
    schlafly16 = "schlafly16"
    hosek18b = "hosek18b"


class AtmFunc(str, Enum):
    merged = "merged"
    merged_bb_supplement = "merged_bb_supplement"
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


def _default_natal_kick_array() -> list[list[float]]:
    return [
        [-100.0, -100.0, -100.0, -100.0, 0.0],
        [-100.0, -100.0, -100.0, -100.0, 0.0],
    ]


def _default_qcrit_array() -> list[float]:
    return [0.0] * 16


def _default_fprimc_array() -> list[float]:
    return [2.0 / 21.0] * 16


def _default_alpha1_array() -> list[float]:
    return [1.0, 1.0]


def _default_acc_lim_array() -> list[int]:
    return [-1, -1]


class BSEDictParams(BaseModel):
    """
    Full set of COSMIC/BSE binary-evolution parameters (the ``BSEDict``).

    Field names match the BSE keys exactly so the dict consumed by
    ``cosmic.evolve.Evolve`` can be produced with :meth:`to_bse_dict`. Defaults
    mirror ``spisea.evolution.COSMIC``'s built-in ``BSEDict='default'`` table.
    """

    # Winds and mass loss
    neta: float = Field(default=0.5, description="Reimers mass-loss coefficient")
    bwind: float = Field(default=0.0, description="Binary enhanced mass loss parameter")
    hewind: float = Field(default=0.5, description="Helium star mass-loss factor")
    windflag: int = Field(default=3, description="Wind prescription (0-3)")
    eddlimflag: int = Field(default=0, description="Eddington-limited wind mass loss flag")
    beta: float = Field(default=0.125, description="Wind velocity factor (beta_w)")
    xi: float = Field(default=0.5, description="Wind accretion efficiency onto companion")
    acc2: float = Field(default=1.5, description="Bondi-Hoyle wind accretion factor")
    LBV_flag: int = Field(default=1, description="Luminous blue variable wind flag")

    # Common envelope
    alpha1: list[float] = Field(
        default_factory=_default_alpha1_array,
        description="Common-envelope efficiency alpha values (length 2)",
    )
    lambdaf: float = Field(default=0.0, description="Binding energy factor lambda")
    ceflag: int = Field(default=1, description="Common-envelope angular-momentum flag")
    cekickflag: int = Field(default=2, description="CE supernova kick handling flag")
    cemergeflag: int = Field(default=1, description="Force CE merger when no core flag")
    cehestarflag: int = Field(default=0, description="He-star donor CE prescription flag")
    qcflag: int = Field(default=5, description="Critical mass-ratio prescription for CE onset")
    qcrit_array: list[float] = Field(
        default_factory=_default_qcrit_array,
        description="Per-kstar critical mass ratios (length 16; 0 uses qcflag)",
    )

    # Tides and rotation
    tflag: int = Field(default=1, description="Tidal circularisation flag")
    ST_tide: int = Field(default=1, description="Star-tracks tides prescription flag")
    fprimc_array: list[float] = Field(
        default_factory=_default_fprimc_array,
        description="Per-kstar tidal coefficient (length 16)",
    )
    htpmb: int = Field(default=1, description="Magnetic braking prescription flag")
    ST_cr: int = Field(default=1, description="Star-tracks critical-rotation flag")
    bdecayfac: int = Field(default=1, description="Magnetic field decay factor flag")
    bconst: float = Field(default=3000, description="Neutron-star magnetic field decay timescale")
    ck: float = Field(default=1000, description="Neutron-star magnetic field decay mass-scale")

    # Supernovae, remnants, and natal kicks
    remnantflag: int = Field(default=4, description="Remnant-mass prescription (0-4)")
    mxns: float = Field(default=3.0, description="Maximum neutron-star mass (Msun)")
    pisn: float = Field(default=-2, description="Pair-instability supernova prescription")
    eddfac: float = Field(default=10, description="Eddington accretion-limit factor")
    gamma: float = Field(default=-2.0, description="Angular-momentum loss prescription (gamma)")
    sigma: float = Field(default=265.0, description="Core-collapse SN kick dispersion (km/s)")
    bhflag: int = Field(default=1, description="Black-hole natal-kick prescription flag")
    bhsigmafrac: float = Field(default=1.0, description="BH kick dispersion fraction of sigma")
    polar_kick_angle: float = Field(default=90, description="Max polar kick angle (degrees)")
    ecsn: float = Field(default=2.25, description="ECSN max He-core mass (Msun)")
    ecsn_mlow: float = Field(default=1.6, description="ECSN min He-core mass (Msun)")
    aic: int = Field(default=1, description="Accretion-induced-collapse ECSN kick flag")
    ussn: int = Field(default=1, description="Ultra-stripped SN kick flag")
    sigmadiv: float = Field(default=-20.0, description="ECSN kick dispersion (km/s)")
    bhspinflag: int = Field(default=0, description="Black-hole spin prescription flag")
    bhspinmag: float = Field(default=0.0, description="Black-hole birth spin magnitude")
    rembar_massloss: float = Field(default=0.5, description="Baryonic remnant mass loss")
    ppi_co_shift: float = Field(default=0.0, description="PPI carbon-oxygen core mass shift")
    ppi_extra_ml: float = Field(default=0.0, description="Extra mass loss during pulsational PISN")
    fryer_fmix: float = Field(default=1.0, description="Fryer remnant-mass mixing factor")
    fryer_mass_limit: int = Field(default=0, description="Fryer remnant-mass limit flag")
    fryer_mcrit_nsbh: float = Field(default=5.75, description="Fryer NS/BH critical mass")
    mm_mu_ns: float = Field(default=400.0, description="Mandel & Mueller NS kick prefactor")
    mm_mu_bh: float = Field(default=200.0, description="Mandel & Mueller BH kick prefactor")
    maltsev_mode: int = Field(default=0, description="Maltsev remnant-mass mode")
    maltsev_fallback: float = Field(default=0.5, description="Maltsev partial-fallback fraction")
    maltsev_pf_prob: float = Field(
        default=0.1,
        description="Maltsev partial-fallback BH formation probability",
    )
    kickflag: int = Field(default=5, description="Natal-kick prescription flag")
    grflag: int = Field(default=1, description="Gravitational-radiation orbital decay flag")
    bhms_coll_flag: int = Field(default=0, description="BH-MS collision treatment flag")
    natal_kick_array: list[list[float]] = Field(
        default_factory=_default_natal_kick_array,
        description="Explicit natal kicks per star (2x5; -100 disables an entry)",
    )

    # White dwarfs, novae, and accretion limits
    wdflag: int = Field(default=1, description="White-dwarf cooling prescription flag")
    epsnov: float = Field(default=0.001, description="Nova mass-accretion retention fraction")
    ifflag: int = Field(default=1, description="Initial-final WD mass relation flag")
    wd_mass_lim: int = Field(default=1, description="Enforce WD mass limit flag")
    don_lim: int = Field(default=-1, description="Donor mass-transfer rate limit flag")
    acc_lim: list[int] = Field(
        default_factory=_default_acc_lim_array,
        description="Accretor mass-transfer rate limit flags (length 2)",
    )
    rtmsflag: int = Field(default=0, description="Radius-at-TMS prescription flag")
    smt_periastron_check: int = Field(default=0, description="Stable mass-transfer periastron check flag")

    # Timesteps, rejuvenation, and miscellaneous
    pts1: float = Field(default=0.001, description="Timestep fraction (MS / HG / HeMS)")
    pts2: float = Field(default=0.01, description="Timestep fraction (HG / GB)")
    pts3: float = Field(default=0.02, description="Timestep fraction (late phases)")
    rejuv_fac: float = Field(default=1.0, description="Mixing rejuvenation factor")
    rejuvflag: int = Field(default=0, description="Rejuvenation prescription flag")
    zsun: float = Field(default=0.02, description="Adopted solar metallicity (Z)")

    def to_bse_dict(self) -> dict[str, Any]:
        """Return the parameter dict keyed by BSE names for COSMIC."""
        return self.model_dump()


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
    cosmic_params: BSEDictParams | None = Field(
        default=None,
        description="COSMIC BSEDict overrides (only used when evo_model=cosmic)",
    )
    cosmic_keep_disrupted_companions: bool = Field(
        default=True,
        description="COSMIC: keep companions ejected from disrupted binaries as singles",
    )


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
    timeout_sec: float = Field(default=120.0, ge=5.0, le=900.0)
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
