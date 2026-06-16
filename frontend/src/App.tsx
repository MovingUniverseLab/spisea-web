import { useCallback, useEffect, useLayoutEffect, useMemo, useRef, useState } from "react";
import Plotly from "plotly.js-dist-min";

type Meta = {
  filters: string[];
  imf_presets: string[];
  multiplicity_kinds: string[];
  evo_models: string[];
  red_laws: string[];
  atm_funcs: string[];
  ifmr_kinds: string[];
};

type ClusterResponse = {
  run_id: string;
  seed_used: number | null;
  columns: string[];
  data: Record<string, (number | boolean | null)[]>;
  n_stars_returned: number;
  n_stars_total: number;
  subsampled: boolean;
  mag_y_col: string;
  mag_x_col: string;
  isochrone: { color: number[]; mag: number[] } | null;
  unresolved_spectrum?: {
    wave_A: number[];
    flux: (number | null)[];
    flux_note?: string;
    n_systems_in_spectrum?: number;
  } | null;
  companion_hist_data?: {
    system_mass?: (number | null)[];
    system_luminosity?: (number | null)[];
    companion_system_idx?: (number | null)[];
    companion_mass?: (number | null)[];
    companion_mass_current?: (number | null)[];
    companion_luminosity?: (number | null)[];
    companion_phase?: (number | null)[];
  } | null;
};

/** What drives marker colors on the CMD (colorbar title includes units). */
type CmdColorBy = "none" | "binarity" | "mass" | "teff" | "logg" | "luminosity";

const CMD_COLOR_BY_OPTIONS: { value: CmdColorBy; label: string }[] = [
  { value: "none", label: "None (solid)" },
  { value: "binarity", label: "Binarity" },
  { value: "mass", label: "Mass" },
  { value: "teff", label: "T_eff" },
  { value: "logg", label: "log g" },
  { value: "luminosity", label: "Luminosity" },
];

/** Second plot under the CMD (extensible). */
type ExtraPlotKind =
  | "none"
  | "luminosity_function"
  | "mass_function"
  | "mass_function_by_phase"
  | "unresolved_spectrum";
type CompanionTreatment = "individual_objects" | "unresolved_systems";
type ThemeMode = "dark" | "light";

const EXTRA_PLOT_OPTIONS: { value: ExtraPlotKind; label: string }[] = [
  { value: "none", label: "None" },
  { value: "luminosity_function", label: "Luminosity function" },
  { value: "mass_function", label: "Mass function" },
  { value: "mass_function_by_phase", label: "Mass function by phase" },
  {
    value: "unresolved_spectrum",
    label: "Unresolved cluster spectrum",
  },
];

const COMPANION_TREATMENT_OPTIONS: { value: CompanionTreatment; label: string }[] = [
  { value: "individual_objects", label: "As individual objects (primary + companions)" },
  { value: "unresolved_systems", label: "As unresolved systems (system mass + summed L)" },
];

/** Downsample spectrum arrays for Plotly (client-side cap). */
const SPECTRUM_PLOT_MAX_POINTS = 8000;

const LF_HIST_BINS = 40;
const THEME_STORAGE_KEY = "spisea-theme-mode";

/**
 * Histogram of log10(L/Lsun): y = dN / d log10(L) (per dex), x = bin centers in log L.
 */
function buildLogLuminosityFunction(
  logL: number[],
  binCount: number
): { xMid: number[]; yPerDex: number[]; nUsed: number; binWidth: number } | null {
  if (logL.length === 0) return null;
  let lo = Math.min(...logL);
  let hi = Math.max(...logL);
  if (!Number.isFinite(lo) || !Number.isFinite(hi)) return null;
  if (hi <= lo) {
    lo -= 0.25;
    hi += 0.25;
  }
  const binWidth = (hi - lo) / binCount;
  const counts = new Array(binCount).fill(0);
  for (const v of logL) {
    if (!Number.isFinite(v)) continue;
    let k = Math.floor(((v - lo) / (hi - lo)) * binCount);
    if (k < 0) k = 0;
    if (k >= binCount) k = binCount - 1;
    counts[k] += 1;
  }
  const xMid = counts.map((_, i) => lo + (i + 0.5) * binWidth);
  const yPerDex = counts.map((c) => c / binWidth);
  return { xMid, yPerDex, nUsed: logL.length, binWidth };
}

/** Histogram of log10(M/Msun): y = dN / d log10(M) (per dex), x = bin centers in log M. */
function buildLogMassFunction(
  logM: number[],
  binCount: number
): { xMid: number[]; yPerDex: number[]; nUsed: number; binWidth: number } | null {
  if (logM.length === 0) return null;
  let lo = Math.min(...logM);
  let hi = Math.max(...logM);
  if (!Number.isFinite(lo) || !Number.isFinite(hi)) return null;
  if (hi <= lo) {
    lo -= 0.25;
    hi += 0.25;
  }
  const binWidth = (hi - lo) / binCount;
  const counts = new Array(binCount).fill(0);
  for (const v of logM) {
    if (!Number.isFinite(v)) continue;
    let k = Math.floor(((v - lo) / (hi - lo)) * binCount);
    if (k < 0) k = 0;
    if (k >= binCount) k = binCount - 1;
    counts[k] += 1;
  }
  const xMid = counts.map((_, i) => lo + (i + 0.5) * binWidth);
  const yPerDex = counts.map((c) => c / binWidth);
  return { xMid, yPerDex, nUsed: logM.length, binWidth };
}

/** SPISEA remnant phases: WD 101, NS 102, BH 103 (see package docs); all others plotted as stars. */
type MassFunctionPhaseKind = "star" | "wd" | "ns" | "bh";

const MASS_FUNCTION_PHASE_STACK: MassFunctionPhaseKind[] = ["star", "wd", "ns", "bh"];

const MASS_FUNCTION_PHASE_LABELS: Record<MassFunctionPhaseKind, string> = {
  star: "Star",
  wd: "WD",
  ns: "NS",
  bh: "BH",
};

function massFunctionPhaseCategory(phase: unknown): MassFunctionPhaseKind {
  const p = typeof phase === "number" && Number.isFinite(phase) ? Math.round(phase) : null;
  if (p === 101) return "wd";
  if (p === 102) return "ns";
  if (p === 103) return "bh";
  return "star";
}

/** Prefer `mass_current` (post-evolution / remnant mass) for LF/MF; fall back to IMF `mass`. */
function histogramMassMsun(
  row: Record<string, (number | boolean | null)[] | undefined>,
  idx: number
): number | null {
  const mc = row.mass_current?.[idx];
  if (typeof mc === "number" && mc > 0 && Number.isFinite(mc)) return mc;
  const m = row.mass?.[idx];
  if (typeof m === "number" && m > 0 && Number.isFinite(m)) return m;
  return null;
}

/** Stacked dN / d log₁₀ M per dex, one series per remnant/stellar phase category. */
function buildStackedLogMassFunctionByPhase(
  points: { logM: number; phase: MassFunctionPhaseKind }[],
  binCount: number
): {
  xMid: number[];
  binWidth: number;
  yPerDexByPhase: Record<MassFunctionPhaseKind, number[]>;
  nUsed: number;
} | null {
  const finite = points.filter((p) => Number.isFinite(p.logM));
  if (!finite.length) return null;
  let lo = Math.min(...finite.map((p) => p.logM));
  let hi = Math.max(...finite.map((p) => p.logM));
  if (!Number.isFinite(lo) || !Number.isFinite(hi)) return null;
  if (hi <= lo) {
    lo -= 0.25;
    hi += 0.25;
  }
  const binWidth = (hi - lo) / binCount;
  const xMid = Array.from({ length: binCount }, (_, i) => lo + (i + 0.5) * binWidth);
  const counts: Record<MassFunctionPhaseKind, number[]> = {
    star: new Array(binCount).fill(0),
    wd: new Array(binCount).fill(0),
    ns: new Array(binCount).fill(0),
    bh: new Array(binCount).fill(0),
  };
  for (const p of finite) {
    let k = Math.floor(((p.logM - lo) / (hi - lo)) * binCount);
    if (k < 0) k = 0;
    if (k >= binCount) k = binCount - 1;
    counts[p.phase][k] += 1;
  }
  const yPerDexByPhase = {} as Record<MassFunctionPhaseKind, number[]>;
  for (const ph of MASS_FUNCTION_PHASE_STACK) {
    yPerDexByPhase[ph] = counts[ph].map((c) => c / binWidth);
  }
  return { xMid, binWidth, yPerDexByPhase, nUsed: finite.length };
}

function downsampleXY(
  x: number[],
  y: (number | null)[],
  maxPoints: number
): { x: number[]; y: number[] } {
  const pairs: { x: number; y: number }[] = [];
  for (let i = 0; i < x.length; i++) {
    const xv = x[i];
    const yv = y[i];
    if (typeof xv !== "number" || yv == null || !Number.isFinite(xv) || !Number.isFinite(yv)) {
      continue;
    }
    pairs.push({ x: xv, y: yv });
  }
  if (pairs.length <= maxPoints) {
    return { x: pairs.map((p) => p.x), y: pairs.map((p) => p.y) };
  }
  const step = (pairs.length - 1) / (maxPoints - 1);
  const outX: number[] = [];
  const outY: number[] = [];
  for (let j = 0; j < maxPoints; j++) {
    const k = Math.round(j * step);
    const p = pairs[Math.min(k, pairs.length - 1)]!;
    outX.push(p.x);
    outY.push(p.y);
  }
  return { x: outX, y: outY };
}

const API = "/api";

const IMF_PRESET_SEGMENTS: Record<string, { massLimits: string; powers: string }> = {
  kroupa_2001: { massLimits: "0.01, 0.08, 0.5, 1, 120", powers: "-0.3, -1.3, -2.3, -2.3" },
  salpeter1955: { massLimits: "0.4, 10", powers: "-2.3" },
  miller_scalo_1979: { massLimits: "0.1, 1, 10, 120", powers: "-1.4, -2.5, -3.3" },
  kennicutt_1983: { massLimits: "0.1, 1, 120", powers: "-1.4, -2.5" },
  weidner_kroupa_2004: { massLimits: "0.01, 0.08, 0.5, 1, 120", powers: "-0.3, -1.3, -2.3, -2.35" },
  custom_broken_powerlaw: { massLimits: "0.07, 0.5, 1, 120", powers: "-1.3, -2.3, -2.3" },
};

const MULT_DEFAULTS = {
  mfAmp: "0.44",
  mfPower: "0.51",
  csfAmp: "0.50",
  csfPower: "0.45",
  csfMax: "3",
  qPower: "-0.4",
  qMin: "0.01",
  aAmp: "379.79953034",
  aBreak: "4.90441533",
  aSlope1: "-1.80171539",
  aSlope2: "4.23325571",
  aStdSlope: "1.19713084",
  aStdIntercept: "1.28974264",
} as const;

/** Max Cartesian product size for multi-run sweeps (server load). */
const MAX_SWEEP_COMBINATIONS = 36;

/**
 * Parse multiple numbers from bracket or comma lists (e.g. [6.7, 10], 6.7 10, 6.7,10).
 * Not used for IMF mass_limits / powers (those stay comma-structured lists).
 */
function parseNumericSweepList(raw: string): number[] {
  const t = raw.trim();
  if (!t) return [];
  const inner = t.startsWith("[") && t.endsWith("]") ? t.slice(1, -1).trim() : t;
  const tokens = inner.split(/[,;\s]+/).map((x) => x.trim()).filter(Boolean);
  return tokens.map((x) => Number(x)).filter((n) => Number.isFinite(n));
}

/** One value per sweepable scalar field (used to build API request bodies). */
type ScenarioValues = {
  log_age: number;
  metallicity: number;
  distance: number;
  aks: number;
  mass_sampling: number;
  cluster_mass: number;
  seed: number | null;
  max_stars: number;
  timeout_sec: number;
  mf_amp: number;
  mf_power: number;
  csf_amp: number;
  csf_power: number;
  csf_max: number;
  q_power: number;
  q_min: number;
  a_amp: number;
  a_break: number;
  a_slope1: number;
  a_slope2: number;
  a_std_slope: number;
  a_std_intercept: number;
  imf_mass_limits: number[];
  imf_powers: number[];
  imf_variant: number;
  cosmic_params: Record<string, unknown>;
};

type ScenarioSweepScalarKey = Exclude<
  keyof ScenarioValues,
  "cosmic_params" | "imf_mass_limits" | "imf_powers"
>;

type SweepDim = {
  key: ScenarioSweepScalarKey | `cosmic_params.${string}`;
  short: string;
  values: (number | null)[]; // null only for seed
};

type SweepBatch = {
  responses: ClusterResponse[];
  labels: string[];
  dims: SweepDim[];
  scenarios: ScenarioValues[];
};

function cartesianTuples<T>(arrays: T[][]): T[][] {
  if (arrays.length === 0) return [[]];
  const [head, ...tail] = arrays;
  const rest = cartesianTuples(tail);
  const out: T[][] = [];
  for (const h of head) {
    for (const r of rest) {
      out.push([h, ...r]);
    }
  }
  return out;
}

function coerceNumList(raw: string, fallback: number, label: string): number[] {
  const p = parseNumericSweepList(raw);
  if (p.length >= 2) return [...p].sort((a, b) => a - b);
  if (p.length === 1) return [p[0]!];
  if (Number.isFinite(fallback)) return [fallback];
  throw new Error(`Invalid ${label}: "${raw}"`);
}

function coerceSeedList(raw: string, fallback: number | null): (number | null)[] {
  const t = raw.trim();
  if (t === "") return [null];
  const p = parseNumericSweepList(t);
  if (p.length >= 2) return [...p].sort((a, b) => a - b);
  if (p.length === 1) return [p[0]!];
  const n = Number(t);
  if (Number.isFinite(n)) return [n];
  if (fallback !== null && Number.isFinite(fallback)) return [fallback];
  throw new Error(`Invalid seed: "${raw}"`);
}

function coerceBseScalarList(raw: string, fallback: number, param: BseParam): number[] {
  const t = raw.trim();
  const values = t ? parseNumericSweepList(t) : [fallback];
  if (!values.length) {
    throw new Error(`Invalid COSMIC parameter ${param.key}: "${raw}"`);
  }
  const normalized = values.length >= 2 ? [...values].sort((a, b) => a - b) : values;
  return param.type === "int" ? normalized.map((v) => Math.round(v)) : normalized;
}

/** Matches `IfmrKind` in `web/backend/app/models.py` when `/meta` is not yet loaded. */
const IFMR_KIND_FALLBACK = ["none", "raithel18", "spera15", "n20_sukhbold"] as const;

const IFMR_KIND_LABELS: Record<string, string> = {
  none: "None",
  raithel18: "Raithel+18",
  spera15: "Spera+15",
  n20_sukhbold: "N20 + Sukhbold",
};

function ifmrSelectOptions(meta: Meta | null): { value: string; label: string }[] {
  const kinds = meta?.ifmr_kinds?.length ? meta.ifmr_kinds : [...IFMR_KIND_FALLBACK];
  return kinds.map((value) => ({
    value,
    label: IFMR_KIND_LABELS[value] ?? value,
  }));
}

/** Friendly display labels for evolution-model and atmosphere enum values. */
const EVO_MODEL_LABELS: Record<string, string> = {
  mistv1: "MISTv1",
  merged_baraffe_pisa_ekstrom_parsec: "Merged: Baraffe+Pisa+Ekstrom+Parsec",
  merged_pisa_ekstrom_parsec: "Merged: Pisa+Ekstrom+Parsec",
  cosmic: "COSMIC (binary evolution)",
};

const ATM_FUNC_LABELS: Record<string, string> = {
  merged: "Merged",
  merged_bb_supplement: "Merged + blackbody supplement",
  castelli: "Castelli+04",
  phoenixv16: "PHOENIX v16",
  btsettl_2015: "BT-Settl 2015",
};

/**
 * COSMIC BSEDict parameters, grouped for the UI.
 *
 * Field keys and defaults mirror `BSEDictParams` in `backend/app/models.py`
 * (which in turn mirrors `spisea.evolution.COSMIC` defaults).
 */
type BseParam = { key: string; label: string; type: "int" | "float"; def: number };
type BseGroup = { title: string; params: BseParam[] };

const BSEDICT_GROUPS: BseGroup[] = [
  {
    title: "Winds & mass loss",
    params: [
      { key: "neta", label: "neta (Reimers coeff)", type: "float", def: 0.5 },
      { key: "bwind", label: "bwind (binary wind)", type: "float", def: 0.0 },
      { key: "hewind", label: "hewind (He-star wind)", type: "float", def: 0.5 },
      { key: "windflag", label: "windflag (wind prescription)", type: "int", def: 3 },
      { key: "eddlimflag", label: "eddlimflag", type: "int", def: 0 },
      { key: "beta", label: "beta (wind velocity factor)", type: "float", def: 0.125 },
      { key: "xi", label: "xi (wind accretion eff)", type: "float", def: 0.5 },
      { key: "acc2", label: "acc2 (Bondi-Hoyle factor)", type: "float", def: 1.5 },
      { key: "LBV_flag", label: "LBV_flag", type: "int", def: 1 },
    ],
  },
  {
    title: "Common envelope",
    params: [
      { key: "lambdaf", label: "lambdaf (binding energy)", type: "float", def: 0.0 },
      { key: "ceflag", label: "ceflag", type: "int", def: 1 },
      { key: "cekickflag", label: "cekickflag", type: "int", def: 2 },
      { key: "cemergeflag", label: "cemergeflag", type: "int", def: 1 },
      { key: "cehestarflag", label: "cehestarflag", type: "int", def: 0 },
      { key: "qcflag", label: "qcflag (crit mass ratio)", type: "int", def: 5 },
    ],
  },
  {
    title: "Tides, rotation & magnetic braking",
    params: [
      { key: "tflag", label: "tflag (tidal circularisation)", type: "int", def: 1 },
      { key: "ST_tide", label: "ST_tide", type: "int", def: 1 },
      { key: "htpmb", label: "htpmb (magnetic braking)", type: "int", def: 1 },
      { key: "ST_cr", label: "ST_cr", type: "int", def: 1 },
      { key: "bdecayfac", label: "bdecayfac (B-field decay)", type: "int", def: 1 },
      { key: "bconst", label: "bconst (B-field decay time)", type: "float", def: 3000 },
      { key: "ck", label: "ck (B-field decay mass)", type: "float", def: 1000 },
    ],
  },
  {
    title: "Supernovae, remnants & natal kicks",
    params: [
      { key: "remnantflag", label: "remnantflag (remnant masses)", type: "int", def: 4 },
      { key: "mxns", label: "mxns (max NS mass)", type: "float", def: 3.0 },
      { key: "pisn", label: "pisn (pair-instability SN)", type: "float", def: -2 },
      { key: "eddfac", label: "eddfac (Eddington limit)", type: "float", def: 10 },
      { key: "gamma", label: "gamma (ang. mom. loss)", type: "float", def: -2.0 },
      { key: "sigma", label: "sigma (CCSN kick, km/s)", type: "float", def: 265.0 },
      { key: "bhflag", label: "bhflag (BH kick)", type: "int", def: 1 },
      { key: "bhsigmafrac", label: "bhsigmafrac", type: "float", def: 1.0 },
      { key: "polar_kick_angle", label: "polar_kick_angle (deg)", type: "float", def: 90 },
      { key: "ecsn", label: "ecsn (ECSN max core)", type: "float", def: 2.25 },
      { key: "ecsn_mlow", label: "ecsn_mlow (ECSN min core)", type: "float", def: 1.6 },
      { key: "aic", label: "aic (AIC ECSN kick)", type: "int", def: 1 },
      { key: "ussn", label: "ussn (ultra-stripped SN)", type: "int", def: 1 },
      { key: "sigmadiv", label: "sigmadiv (ECSN kick, km/s)", type: "float", def: -20.0 },
      { key: "bhspinflag", label: "bhspinflag", type: "int", def: 0 },
      { key: "bhspinmag", label: "bhspinmag", type: "float", def: 0.0 },
      { key: "rembar_massloss", label: "rembar_massloss", type: "float", def: 0.5 },
      { key: "ppi_co_shift", label: "ppi_co_shift", type: "float", def: 0.0 },
      { key: "ppi_extra_ml", label: "ppi_extra_ml", type: "float", def: 0.0 },
      { key: "fryer_fmix", label: "fryer_fmix", type: "float", def: 1.0 },
      { key: "fryer_mass_limit", label: "fryer_mass_limit", type: "int", def: 0 },
      { key: "fryer_mcrit_nsbh", label: "fryer_mcrit_nsbh", type: "float", def: 5.75 },
      { key: "mm_mu_ns", label: "mm_mu_ns (MM20 NS kick)", type: "float", def: 400.0 },
      { key: "mm_mu_bh", label: "mm_mu_bh (MM20 BH kick)", type: "float", def: 200.0 },
      { key: "maltsev_mode", label: "maltsev_mode", type: "int", def: 0 },
      { key: "maltsev_fallback", label: "maltsev_fallback", type: "float", def: 0.5 },
      { key: "maltsev_pf_prob", label: "maltsev_pf_prob", type: "float", def: 0.1 },
      { key: "kickflag", label: "kickflag", type: "int", def: 5 },
      { key: "grflag", label: "grflag (GR orbital decay)", type: "int", def: 1 },
      { key: "bhms_coll_flag", label: "bhms_coll_flag", type: "int", def: 0 },
    ],
  },
  {
    title: "White dwarfs, novae & accretion",
    params: [
      { key: "wdflag", label: "wdflag (WD cooling)", type: "int", def: 1 },
      { key: "epsnov", label: "epsnov (nova retention)", type: "float", def: 0.001 },
      { key: "ifflag", label: "ifflag (initial-final WD)", type: "int", def: 1 },
      { key: "wd_mass_lim", label: "wd_mass_lim", type: "int", def: 1 },
      { key: "don_lim", label: "don_lim (donor limit)", type: "int", def: -1 },
      { key: "rtmsflag", label: "rtmsflag", type: "int", def: 0 },
      { key: "smt_periastron_check", label: "smt_periastron_check", type: "int", def: 0 },
    ],
  },
  {
    title: "Timesteps, rejuvenation & misc",
    params: [
      { key: "pts1", label: "pts1 (timestep MS/HG/HeMS)", type: "float", def: 0.001 },
      { key: "pts2", label: "pts2 (timestep HG/GB)", type: "float", def: 0.01 },
      { key: "pts3", label: "pts3 (timestep late)", type: "float", def: 0.02 },
      { key: "rejuv_fac", label: "rejuv_fac", type: "float", def: 1.0 },
      { key: "rejuvflag", label: "rejuvflag", type: "int", def: 0 },
      { key: "zsun", label: "zsun (adopted solar Z)", type: "float", def: 0.02 },
    ],
  },
];

const BSEDICT_SCALAR_PARAMS: BseParam[] = BSEDICT_GROUPS.flatMap((g) => g.params);

/** Array-valued BSEDict params, edited as JSON text. */
const BSEDICT_ARRAY_DEFAULTS: Record<string, number[] | number[][]> = {
  alpha1: [1, 1],
  natal_kick_array: [
    [-100, -100, -100, -100, 0],
    [-100, -100, -100, -100, 0],
  ],
  acc_lim: [-1, -1],
  qcrit_array: Array(16).fill(0),
  fprimc_array: Array(16).fill(2 / 21),
};

const BSEDICT_ARRAY_PARAMS: { key: string; label: string }[] = [
  { key: "alpha1", label: "alpha1 (2)" },
  { key: "natal_kick_array", label: "natal_kick_array (2×5)" },
  { key: "acc_lim", label: "acc_lim (2)" },
  { key: "qcrit_array", label: "qcrit_array (16)" },
  { key: "fprimc_array", label: "fprimc_array (16)" },
];

function defaultBseDictText(): Record<string, string> {
  const out: Record<string, string> = {};
  for (const p of BSEDICT_SCALAR_PARAMS) out[p.key] = String(p.def);
  for (const p of BSEDICT_ARRAY_PARAMS) {
    out[p.key] = JSON.stringify(BSEDICT_ARRAY_DEFAULTS[p.key]);
  }
  return out;
}

/**
 * Parse the BSEDict text state into a typed object for the API.
 * Throws a descriptive Error on invalid input.
 */
function buildCosmicParams(bse: Record<string, string>): Record<string, unknown> {
  const out: Record<string, unknown> = {};
  for (const p of BSEDICT_SCALAR_PARAMS) {
    const raw = (bse[p.key] ?? String(p.def)).trim();
    const values = coerceBseScalarList(raw, p.def, p);
    out[p.key] = values[0]!;
  }
  for (const p of BSEDICT_ARRAY_PARAMS) {
    const raw = (bse[p.key] ?? "").trim();
    let parsed: unknown;
    try {
      parsed = JSON.parse(raw);
    } catch {
      throw new Error(`Invalid COSMIC parameter ${p.key}: expected JSON array, got "${raw}"`);
    }
    if (!Array.isArray(parsed)) {
      throw new Error(`Invalid COSMIC parameter ${p.key}: must be a JSON array`);
    }
    if (p.key === "natal_kick_array") {
      if (
        parsed.length !== 2 ||
        !parsed.every((row) => Array.isArray(row) && row.length === 5)
      ) {
        throw new Error("natal_kick_array must be a 2×5 array");
      }
    } else if (p.key === "alpha1" || p.key === "acc_lim") {
      if (parsed.length !== 2) {
        throw new Error(`${p.key} must have length 2`);
      }
    } else if (parsed.length !== 16) {
      throw new Error(`${p.key} must have length 16`);
    }
    out[p.key] = parsed;
  }
  return out;
}

type ImfVariant = {
  massLimits: number[];
  powers: number[];
};

function parseImfSweepGroups(raw: string, label: string): number[][] {
  const groups = raw
    .split("|")
    .map((s) => s.trim())
    .filter(Boolean);
  if (!groups.length) throw new Error(`Invalid ${label}: empty input`);
  return groups.map((g, i) => {
    const values = parseNumericSweepList(g);
    if (!values.length) {
      throw new Error(`Invalid ${label} group ${i + 1}: "${g}"`);
    }
    return values;
  });
}

function buildImfVariants(massLimitsRaw: string, powersRaw: string): ImfVariant[] {
  const massGroups = parseImfSweepGroups(massLimitsRaw, "mass limits");
  const powerGroups = parseImfSweepGroups(powersRaw, "powers");
  const n = Math.max(massGroups.length, powerGroups.length);

  if (massGroups.length !== 1 && massGroups.length !== n) {
    throw new Error(
      "mass limits must provide either one group or match the number of powers groups"
    );
  }
  if (powerGroups.length !== 1 && powerGroups.length !== n) {
    throw new Error("powers must provide either one group or match the number of mass limits groups");
  }

  const variants: ImfVariant[] = [];
  for (let i = 0; i < n; i++) {
    const massLimits = (massGroups.length === 1 ? massGroups[0] : massGroups[i])!;
    const powers = (powerGroups.length === 1 ? powerGroups[0] : powerGroups[i])!;
    if (massLimits.length !== powers.length + 1) {
      throw new Error(
        `IMF variant ${i + 1}: len(mass_limits) must equal len(powers) + 1 (got ${massLimits.length} and ${powers.length})`
      );
    }
    variants.push({ massLimits, powers });
  }
  return variants;
}

function firstImfVariantLenient(massLimitsRaw: string, powersRaw: string): ImfVariant {
  const firstMass = massLimitsRaw
    .split("|")[0]
    ?.trim();
  const firstPower = powersRaw
    .split("|")[0]
    ?.trim();
  const massLimits = parseNumericSweepList(firstMass ?? "");
  const powers = parseNumericSweepList(firstPower ?? "");
  return {
    massLimits: massLimits.length ? massLimits : [0.01, 0.08, 0.5, 1, 120],
    powers: powers.length ? powers : [-0.3, -1.3, -2.3, -2.3],
  };
}

/**
 * Flat index into `cartesianTuples(dims.map(d => d.values))` order (first dim varies slowest).
 * `axisIndex` has one entry per swept dimension, in the order dimensions appear in `dims`.
 */
function flatIndexFromSweepAxes(dims: SweepDim[], axisIndex: number[]): number {
  const slotForKey = new Map<string, number>();
  let slot = 0;
  for (const d of dims) {
    if (d.values.length > 1) {
      slotForKey.set(String(d.key), slot);
      slot++;
    }
  }
  let flat = 0;
  let stride = 1;
  for (let j = dims.length - 1; j >= 0; j--) {
    const d = dims[j]!;
    const len = d.values.length;
    const s = slotForKey.get(String(d.key));
    const idx = s !== undefined ? (axisIndex[s] ?? 0) : 0;
    flat += Math.min(Math.max(0, idx), len - 1) * stride;
    stride *= len;
  }
  return flat;
}

function stripThroughputFilename(s: string): string {
  const base = s.trim().split(/[\\/]/).pop() ?? s.trim();
  return base.replace(/\.fits(\.gz)?$/i, "");
}

/** Group key for CDBS / Synphot throughput table stems (no commas). */
function throughputInstrumentGroup(stem: string): string {
  const segs = stem
    .split("_")
    .map((p) => p.trim())
    .filter(Boolean);
  for (const seg of segs) {
    if (/^wfpc\d*$/i.test(seg)) {
      return "wfpc";
    }
  }
  const head = segs[0];
  return head ? head.toLowerCase() : "other";
}

function filterInstrumentKey(filter: string): string {
  const s = filter.trim();
  if (!s) return "other";

  // SPISEA / pysynphot obs strings: "wfc3,ir,f127m", "jwst,F200W", ...
  if (s.includes(",")) {
    return s.split(",")[0].trim() || "other";
  }

  // Long throughput names: use token before first "_" (e.g. "jwst_nircam_..."),
  // with WFPC1/WFPC2 (and optional "hst_" prefix) folded under "wfpc".
  return throughputInstrumentGroup(stripThroughputFilename(s));
}

function ensureAtLeastTwoFilters(next: string[], available: string[]): string[] {
  const avail = new Set(available);
  const uniq = Array.from(new Set(next.filter((f) => avail.has(f))));
  if (uniq.length >= 2) {
    return uniq.sort();
  }
  const preferred = ["nirc2,J", "nirc2,Kp"].filter((f) => avail.has(f));
  const merged = Array.from(new Set([...uniq, ...preferred]));
  if (merged.length >= 2) {
    return merged.sort();
  }
  const rest = available.filter((f) => !merged.includes(f));
  while (merged.length < 2 && rest.length) {
    merged.push(rest.shift()!);
  }
  return merged.sort();
}

/** Side-by-side layout breakpoint (matches CSS for stacked narrow view). */
const WIDE_LAYOUT_QUERY = "(min-width: 1101px)";
const SIDEBAR_COL_PX = 320;
const SIDEBAR_RAIL_PX = 44;

/** Main column min width (px) to keep full logo + caption beside sweep rail without crowding the title. */
const BRAND_SWEEP_FULL_MIN_MAIN_PX = 700;

function useWideLayout(): boolean {
  const [wide, setWide] = useState(() =>
    typeof window !== "undefined" ? window.matchMedia(WIDE_LAYOUT_QUERY).matches : true
  );
  useEffect(() => {
    const mq = window.matchMedia(WIDE_LAYOUT_QUERY);
    const go = () => setWide(mq.matches);
    go();
    mq.addEventListener("change", go);
    return () => mq.removeEventListener("change", go);
  }, []);
  return wide;
}

export default function App() {
  const [themeMode, setThemeMode] = useState<ThemeMode>(() => {
    if (typeof window === "undefined") return "dark";
    const saved = window.localStorage.getItem(THEME_STORAGE_KEY);
    return saved === "light" ? "light" : "dark";
  });
  const [meta, setMeta] = useState<Meta | null>(null);
  const [metaErr, setMetaErr] = useState<string | null>(null);

  const [logAge, setLogAge] = useState("6.7");
  const [metallicity, setMetallicity] = useState("0.0");
  const [distance, setDistance] = useState("4000");
  const [aks, setAks] = useState("2.4");
  const [massSampling, setMassSampling] = useState("5");
  const [evoModel, setEvoModel] = useState("merged_baraffe_pisa_ekstrom_parsec");
  const [redLaw, setRedLaw] = useState("nishiyama09");
  const [atmFunc, setAtmFunc] = useState("merged");
  const [cosmicAdvOpen, setCosmicAdvOpen] = useState(false);
  const [cosmicKeepDisrupted, setCosmicKeepDisrupted] = useState(true);
  const [bseDict, setBseDict] = useState<Record<string, string>>(() =>
    defaultBseDictText()
  );
  const [filters, setFilters] = useState<string[]>(["nirc2,J", "nirc2,Kp"]);
  const [filterGroupOpen, setFilterGroupOpen] = useState<Record<string, boolean>>({});

  const [imfPreset, setImfPreset] = useState("kroupa_2001");
  const [massLimitsStr, setMassLimitsStr] = useState(
    IMF_PRESET_SEGMENTS.kroupa_2001.massLimits
  );
  const [powersStr, setPowersStr] = useState(IMF_PRESET_SEGMENTS.kroupa_2001.powers);
  const [imfAdvOpen, setImfAdvOpen] = useState(false);
  const [multiplicity, setMultiplicity] = useState("none");
  const [multAdvOpen, setMultAdvOpen] = useState(false);
  const [mfAmp, setMfAmp] = useState(MULT_DEFAULTS.mfAmp);
  const [mfPower, setMfPower] = useState(MULT_DEFAULTS.mfPower);
  const [csfAmp, setCsfAmp] = useState(MULT_DEFAULTS.csfAmp);
  const [csfPower, setCsfPower] = useState(MULT_DEFAULTS.csfPower);
  const [csfMax, setCsfMax] = useState(MULT_DEFAULTS.csfMax);
  const [qPower, setQPower] = useState(MULT_DEFAULTS.qPower);
  const [qMin, setQMin] = useState(MULT_DEFAULTS.qMin);
  const [companionMax, setCompanionMax] = useState(false);
  const [aAmp, setAAmp] = useState(MULT_DEFAULTS.aAmp);
  const [aBreak, setABreak] = useState(MULT_DEFAULTS.aBreak);
  const [aSlope1, setASlope1] = useState(MULT_DEFAULTS.aSlope1);
  const [aSlope2, setASlope2] = useState(MULT_DEFAULTS.aSlope2);
  const [aStdSlope, setAStdSlope] = useState(MULT_DEFAULTS.aStdSlope);
  const [aStdIntercept, setAStdIntercept] = useState(MULT_DEFAULTS.aStdIntercept);
  const [ifmr, setIfmr] = useState("none");
  const [clusterMass, setClusterMass] = useState("10000");
  const [seed, setSeed] = useState("42");
  const [maxStars, setMaxStars] = useState("20000");
  const [timeoutSec, setTimeoutSec] = useState("120");

  const [magY, setMagY] = useState("nirc2,J");
  const [magX, setMagX] = useState("nirc2,Kp");

  const [showIso, setShowIso] = useState(false);
  const [cmdColorBy, setCmdColorBy] = useState<CmdColorBy>("mass");

  const [massMin, setMassMin] = useState("");
  const [massMax, setMassMax] = useState("");
  const [magMax, setMagMax] = useState("");
  const [magMin, setMagMin] = useState("");
  const [singlesOnly, setSinglesOnly] = useState(false);
  const [extraPlotKind, setExtraPlotKind] = useState<ExtraPlotKind>("luminosity_function");
  const [companionTreatment, setCompanionTreatment] = useState<CompanionTreatment>(
    "individual_objects"
  );

  const [loading, setLoading] = useState(false);
  const [downloadingFits, setDownloadingFits] = useState(false);
  const [downloadingNotebook, setDownloadingNotebook] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const [batch, setBatch] = useState<SweepBatch | null>(null);
  const [sweepAxisIndex, setSweepAxisIndex] = useState<number[]>([]);

  const sweepMultiDims = useMemo(
    () => batch?.dims.filter((d) => d.values.length > 1) ?? [],
    [batch]
  );

  const hasSweepRail =
    !!batch && batch.responses.length > 1 && sweepMultiDims.length > 0;

  const { resp, sweepFlatIndex } = useMemo(() => {
    if (!batch?.responses.length || !batch.dims.length) {
      return { resp: null as ClusterResponse | null, sweepFlatIndex: 0 };
    }
    const multi = batch.dims.filter((d) => d.values.length > 1);
    let flat = 0;
    if (multi.length > 0) {
      const axes =
        sweepAxisIndex.length === multi.length
          ? sweepAxisIndex
          : Array.from({ length: multi.length }, (_, i) => sweepAxisIndex[i] ?? 0);
      flat = flatIndexFromSweepAxes(batch.dims, axes);
      flat = Math.max(0, Math.min(flat, batch.responses.length - 1));
    }
    return {
      resp: batch.responses[flat] ?? null,
      sweepFlatIndex: flat,
    };
  }, [batch, sweepAxisIndex]);

  const plotRef = useRef<HTMLDivElement>(null);
  const lfPlotRef = useRef<HTMLDivElement>(null);
  const specPlotRef = useRef<HTMLDivElement>(null);
  const cmdPanelMainRef = useRef<HTMLDivElement>(null);

  const wideLayout = useWideLayout();
  const [populationOpen, setPopulationOpen] = useState(true);
  const [isochroneOpen, setIsochroneOpen] = useState(true);

  const ifmrOptions = useMemo(() => ifmrSelectOptions(meta), [meta]);

  const [cmdMainWidth, setCmdMainWidth] = useState(0);
  useLayoutEffect(() => {
    const el = cmdPanelMainRef.current;
    if (!el || typeof ResizeObserver === "undefined") {
      setCmdMainWidth(el?.getBoundingClientRect().width ?? 0);
      return;
    }
    const ro = new ResizeObserver(() => {
      setCmdMainWidth(el.getBoundingClientRect().width);
    });
    ro.observe(el);
    setCmdMainWidth(el.getBoundingClientRect().width);
    return () => ro.disconnect();
  }, [wideLayout, hasSweepRail]);

  const brandSweepCompact =
    hasSweepRail &&
    wideLayout &&
    cmdMainWidth > 0 &&
    cmdMainWidth < BRAND_SWEEP_FULL_MIN_MAIN_PX;
  const brandSweepOffset = hasSweepRail && wideLayout && !brandSweepCompact;

  const gridTemplateColumns = wideLayout
    ? `${populationOpen ? SIDEBAR_COL_PX : SIDEBAR_RAIL_PX}px ${
        isochroneOpen ? SIDEBAR_COL_PX : SIDEBAR_RAIL_PX
      }px minmax(0, 1fr)`
    : "minmax(0, 1fr)";

  const showPopulationPanel = !wideLayout || populationOpen;
  const showIsochronePanel = !wideLayout || isochroneOpen;

  useEffect(() => {
    document.documentElement.setAttribute("data-theme", themeMode);
    window.localStorage.setItem(THEME_STORAGE_KEY, themeMode);
  }, [themeMode]);

  const plotTheme = useMemo(
    () =>
      themeMode === "light"
        ? {
            basePoint: "#2f79c0",
            binaryPoint: "#d56445",
            isoLine: "#889b2c",
            spectrumLine: "#8e63a6",
            histogramBar: "#4f8fbe",
            phaseMfStar: "#3d8f5a",
            phaseMfWd: "#5c9fd4",
            phaseMfNs: "#9468bd",
            phaseMfBh: "#2a2830",
            paperBg: "#ffffff",
            plotBg: "#ffffff",
            text: "#1f2733",
            grid: "#d7dde8",
            note: "#647286",
          }
        : {
            basePoint: "#6ab0ff",
            binaryPoint: "#ff8b6a",
            isoLine: "#c8d464",
            spectrumLine: "#c89fd4",
            histogramBar: "#5a9fd4",
            phaseMfStar: "#5cbf8a",
            phaseMfWd: "#6ec8f0",
            phaseMfNs: "#b894e8",
            phaseMfBh: "#f0c050",
            paperBg: "#151820",
            plotBg: "#151820",
            text: "#c8cdd5",
            grid: "#2a3140",
            note: "#8a9aad",
          },
    [themeMode]
  );

  useEffect(() => {
    if (!wideLayout) return;
    const id = window.requestAnimationFrame(() => {
      window.dispatchEvent(new Event("resize"));
    });
    return () => window.cancelAnimationFrame(id);
  }, [populationOpen, isochroneOpen, wideLayout, extraPlotKind, sweepAxisIndex]);

  useEffect(() => {
    if (!filters.includes(magY)) setMagY(filters[0] ?? "nirc2,J");
    if (!filters.includes(magX)) setMagX(filters[1] ?? filters[0] ?? "nirc2,Kp");
  }, [filters, magY, magX]);

  const availableFilters =
    meta?.filters && meta.filters.length > 0
      ? meta.filters
      : ["nirc2,J", "nirc2,Kp"];

  const filterGroups = useMemo(() => {
    const provisional = availableFilters.map((f) => ({
      f,
      k: filterInstrumentKey(f),
    }));
    const counts = new Map<string, number>();
    for (const { k } of provisional) {
      counts.set(k, (counts.get(k) ?? 0) + 1);
    }
    const m = new Map<string, string[]>();
    for (const { f, k } of provisional) {
      const groupKey = counts.get(k) === 1 ? "other" : k;
      const arr = m.get(groupKey) ?? [];
      arr.push(f);
      m.set(groupKey, arr);
    }
    return Array.from(m.entries())
      .map(([key, flist]) => ({
        key,
        label: key === "other" ? `Other (${flist.length})` : key,
        filters: flist.sort(),
      }))
      .sort((a, b) => {
        // Put aggregated singletons first so CDBS / one-off filters are not buried below the fold.
        const rank = (k: string) => (k === "other" ? 0 : 1);
        const d = rank(a.key) - rank(b.key);
        if (d !== 0) return d;
        return a.label.localeCompare(b.label);
      });
  }, [availableFilters]);

  useEffect(() => {
    setFilterGroupOpen((prev) => {
      const next = { ...prev };
      for (const g of filterGroups) {
        const selectedHere = g.filters.some((f) => filters.includes(f));
        if (next[g.key] === undefined && selectedHere) {
          next[g.key] = true;
        }
      }
      return next;
    });
  }, [filterGroups, filters]);

  useEffect(() => {
    fetch(`${API}/meta`)
      .then((r) => {
        if (!r.ok) throw new Error(`meta ${r.status}`);
        return r.json();
      })
      .then((j: Meta) => {
        setMeta(j);
        setEvoModel((e) => j.evo_models.includes(e) ? e : j.evo_models[0]);
        setRedLaw((e) => j.red_laws.includes(e) ? e : j.red_laws[0]);
        setAtmFunc((e) => j.atm_funcs.includes(e) ? e : j.atm_funcs[0]);
        setIfmr((e) => (j.ifmr_kinds.includes(e) ? e : j.ifmr_kinds[0] ?? "none"));
      })
      .catch((e: Error) => setMetaErr(e.message));
  }, []);

  const applyImfPresetSegments = useCallback((presetKey: string) => {
    const preset = IMF_PRESET_SEGMENTS[presetKey];
    if (!preset) return;
    setMassLimitsStr(preset.massLimits);
    setPowersStr(preset.powers);
  }, []);

  const handleEvoModelChange = useCallback((value: string) => {
    setEvoModel(value);
    if (value === "cosmic") {
      // COSMIC evolves binaries, so it needs a multiplicity model and works
      // best with the blackbody-supplemented atmospheres (covers compact
      // remnants). Nudge sensible defaults without clobbering deliberate picks.
      setMultiplicity((m) => (m === "none" ? "resolved_dk" : m));
      setAtmFunc((a) => (a === "merged" ? "merged_bb_supplement" : a));
      setTimeoutSec((t) => {
        const n = Number(t);
        return Number.isFinite(n) && n >= 900 ? t : "900";
      });
      setCosmicAdvOpen(true);
    }
  }, []);

  const resetBseDictDefaults = useCallback(() => {
    setBseDict(defaultBseDictText());
    setCosmicKeepDisrupted(true);
  }, []);

  const resetImfDefaults = useCallback(() => {
    applyImfPresetSegments(imfPreset);
  }, [applyImfPresetSegments, imfPreset]);

  const applyMultiplicityDefaults = useCallback((kind: string) => {
    setMfAmp(MULT_DEFAULTS.mfAmp);
    setMfPower(MULT_DEFAULTS.mfPower);
    setCsfAmp(MULT_DEFAULTS.csfAmp);
    setCsfPower(MULT_DEFAULTS.csfPower);
    setCsfMax(MULT_DEFAULTS.csfMax);
    setQPower(MULT_DEFAULTS.qPower);
    setQMin(MULT_DEFAULTS.qMin);
    setAAmp(MULT_DEFAULTS.aAmp);
    setABreak(MULT_DEFAULTS.aBreak);
    setASlope1(MULT_DEFAULTS.aSlope1);
    setASlope2(MULT_DEFAULTS.aSlope2);
    setAStdSlope(MULT_DEFAULTS.aStdSlope);
    setAStdIntercept(MULT_DEFAULTS.aStdIntercept);
    if (kind === "resolved_dk") {
      setCompanionMax(true);
    } else {
      setCompanionMax(false);
    }
  }, []);

  const readScenarioFromForm = useCallback((): ScenarioValues => {
    const firstImf = firstImfVariantLenient(massLimitsStr, powersStr);
    return {
      log_age: Number(logAge),
      metallicity: Number(metallicity),
      distance: Number(distance),
      aks: Number(aks),
      mass_sampling: Number(massSampling),
      cluster_mass: Number(clusterMass),
      seed: seed.trim() === "" ? null : Number(seed),
      max_stars: Number(maxStars),
      timeout_sec: Number(timeoutSec),
      cosmic_params: evoModel === "cosmic" ? buildCosmicParams(bseDict) : {},
      mf_amp: Number(mfAmp),
      mf_power: Number(mfPower),
      csf_amp: Number(csfAmp),
      csf_power: Number(csfPower),
      csf_max: Number(csfMax),
      q_power: Number(qPower),
      q_min: Number(qMin),
      a_amp: Number(aAmp),
      a_break: Number(aBreak),
      a_slope1: Number(aSlope1),
      a_slope2: Number(aSlope2),
      a_std_slope: Number(aStdSlope),
      a_std_intercept: Number(aStdIntercept),
      imf_mass_limits: firstImf.massLimits,
      imf_powers: firstImf.powers,
      imf_variant: 1,
    };
  }, [
    logAge,
    metallicity,
    distance,
    aks,
    massSampling,
    clusterMass,
    seed,
    maxStars,
    timeoutSec,
    evoModel,
    bseDict,
    mfAmp,
    mfPower,
    csfAmp,
    csfPower,
    csfMax,
    qPower,
    qMin,
    aAmp,
    aBreak,
    aSlope1,
    aSlope2,
    aStdSlope,
    aStdIntercept,
    massLimitsStr,
    powersStr,
  ]);

  const currentScenario = useMemo(() => {
    if (batch?.scenarios?.[sweepFlatIndex]) return batch.scenarios[sweepFlatIndex]!;
    return readScenarioFromForm();
  }, [batch, sweepFlatIndex, readScenarioFromForm]);

  const buildRequest = useCallback(
    (sc: ScenarioValues): object => {
      return {
        isochrone: {
          log_age: sc.log_age,
          metallicity: sc.metallicity,
          distance: sc.distance,
          aks: sc.aks,
          mass_sampling: sc.mass_sampling,
          filters,
          evo_model: evoModel,
          red_law: redLaw,
          atm_func: atmFunc,
          ...(evoModel === "cosmic"
            ? {
                cosmic_params: sc.cosmic_params,
                cosmic_keep_disrupted_companions: cosmicKeepDisrupted,
              }
            : {}),
        },
        imf: {
          preset: imfPreset,
          mass_limits: sc.imf_mass_limits,
          powers: sc.imf_powers,
        },
        multiplicity,
        multiplicity_unresolved:
          multiplicity === "unresolved_lu13"
            ? {
                mf_amp: sc.mf_amp,
                mf_power: sc.mf_power,
                csf_amp: sc.csf_amp,
                csf_power: sc.csf_power,
                csf_max: sc.csf_max,
                q_power: sc.q_power,
                q_min: sc.q_min,
                companion_max: companionMax,
              }
            : null,
        multiplicity_resolved_dk:
          multiplicity === "resolved_dk"
            ? {
                mf_amp: sc.mf_amp,
                mf_power: sc.mf_power,
                csf_amp: sc.csf_amp,
                csf_power: sc.csf_power,
                csf_max: sc.csf_max,
                q_power: sc.q_power,
                q_min: sc.q_min,
                companion_max: companionMax,
                a_amp: sc.a_amp,
                a_break: sc.a_break,
                a_slope1: sc.a_slope1,
                a_slope2: sc.a_slope2,
                a_std_slope: sc.a_std_slope,
                a_std_intercept: sc.a_std_intercept,
              }
            : null,
        cluster_mass: sc.cluster_mass,
        ifmr,
        seed: sc.seed,
        max_stars: sc.max_stars,
        include_isochrone_cmd: showIso,
        isochrone_cmd_max_points: 500,
        mag_y_filter: magY,
        mag_x_filter: magX,
        timeout_sec: sc.timeout_sec,
        include_unresolved_spectrum: extraPlotKind === "unresolved_spectrum",
        unresolved_spectrum_max_points: 8000,
      };
    },
    [
      filters,
      evoModel,
      redLaw,
      atmFunc,
      bseDict,
      cosmicKeepDisrupted,
      imfPreset,
      multiplicity,
      companionMax,
      showIso,
      magY,
      magX,
      ifmr,
      extraPlotKind,
    ]
  );

  const runCluster = useCallback(async () => {
    setLoading(true);
    setError(null);
    try {
      const base = readScenarioFromForm();
      const imfVariants = buildImfVariants(massLimitsStr, powersStr);
      const dims: SweepDim[] = [
        {
          key: "log_age",
          short: "log₁₀ age",
          values: coerceNumList(logAge, base.log_age, "log₁₀ age (yr)"),
        },
        {
          key: "metallicity",
          short: "[M/H]",
          values: coerceNumList(metallicity, base.metallicity, "metallicity"),
        },
        {
          key: "distance",
          short: "d (pc)",
          values: coerceNumList(distance, base.distance, "distance (pc)"),
        },
        { key: "aks", short: "A_Ks", values: coerceNumList(aks, base.aks, "A_Ks") },
        {
          key: "mass_sampling",
          short: "mass samp.",
          values: coerceNumList(massSampling, base.mass_sampling, "mass sampling"),
        },
        {
          key: "cluster_mass",
          short: "M_cl",
          values: coerceNumList(clusterMass, base.cluster_mass, "cluster mass (M⊙)"),
        },
        {
          key: "seed",
          short: "seed",
          values: coerceSeedList(seed, base.seed),
        },
        {
          key: "max_stars",
          short: "max stars",
          values: coerceNumList(maxStars, base.max_stars, "max stars"),
        },
        {
          key: "timeout_sec",
          short: "timeout s",
          values: coerceNumList(timeoutSec, base.timeout_sec, "timeout (s)"),
        },
        {
          key: "imf_variant",
          short: "IMF set",
          values: Array.from({ length: imfVariants.length }, (_, i) => i + 1),
        },
      ];

      if (multiplicity === "unresolved_lu13" || multiplicity === "resolved_dk") {
        dims.push(
          { key: "mf_amp", short: "MF amp", values: coerceNumList(mfAmp, base.mf_amp, "MF amp") },
          {
            key: "mf_power",
            short: "MF pow",
            values: coerceNumList(mfPower, base.mf_power, "MF power"),
          },
          {
            key: "csf_amp",
            short: "CSF amp",
            values: coerceNumList(csfAmp, base.csf_amp, "CSF amp"),
          },
          {
            key: "csf_power",
            short: "CSF pow",
            values: coerceNumList(csfPower, base.csf_power, "CSF power"),
          },
          { key: "csf_max", short: "CSF max", values: coerceNumList(csfMax, base.csf_max, "CSF max") },
          {
            key: "q_power",
            short: "q pow",
            values: coerceNumList(qPower, base.q_power, "q power"),
          },
          { key: "q_min", short: "q min", values: coerceNumList(qMin, base.q_min, "q min") }
        );
      }
      if (multiplicity === "resolved_dk") {
        dims.push(
          { key: "a_amp", short: "a amp", values: coerceNumList(aAmp, base.a_amp, "a amp") },
          {
            key: "a_break",
            short: "a break",
            values: coerceNumList(aBreak, base.a_break, "a break"),
          },
          {
            key: "a_slope1",
            short: "a s1",
            values: coerceNumList(aSlope1, base.a_slope1, "a slope1"),
          },
          {
            key: "a_slope2",
            short: "a s2",
            values: coerceNumList(aSlope2, base.a_slope2, "a slope2"),
          },
          {
            key: "a_std_slope",
            short: "aσ slp",
            values: coerceNumList(aStdSlope, base.a_std_slope, "a std slope"),
          },
          {
            key: "a_std_intercept",
            short: "aσ int",
            values: coerceNumList(aStdIntercept, base.a_std_intercept, "a std intercept"),
          }
        );
      }
      if (evoModel === "cosmic") {
        for (const p of BSEDICT_SCALAR_PARAMS) {
          const baseValue = base.cosmic_params[p.key];
          dims.push({
            key: `cosmic_params.${p.key}` as `cosmic_params.${string}`,
            short: p.key,
            values: coerceBseScalarList(
              bseDict[p.key] ?? String(p.def),
              typeof baseValue === "number" ? baseValue : p.def,
              p
            ),
          });
        }
      }

      const valueArrays = dims.map((d) => d.values);
      const tuples = cartesianTuples(valueArrays);
      if (tuples.length > MAX_SWEEP_COMBINATIONS) {
        throw new Error(
          `Too many parameter combinations (${tuples.length}). Maximum is ${MAX_SWEEP_COMBINATIONS}. Shorten your lists.`
        );
      }

      const scenarios: ScenarioValues[] = tuples.map((tuple) => {
        const row: ScenarioValues = { ...base };
        dims.forEach((d, i) => {
          const v = tuple[i];
          const key = String(d.key);
          if (key.startsWith("cosmic_params.")) {
            row.cosmic_params = {
              ...row.cosmic_params,
              [key.slice("cosmic_params.".length)]: v,
            };
          } else {
            (row as unknown as Record<string, number | null>)[key] = v as number | null;
          }
        });
        const variantIdx = Math.max(0, Math.min(imfVariants.length - 1, row.imf_variant - 1));
        row.imf_mass_limits = imfVariants[variantIdx]!.massLimits;
        row.imf_powers = imfVariants[variantIdx]!.powers;
        return row;
      });

      const labels = tuples.map((tuple) => {
        const parts = dims
          .map((d, i) => (d.values.length > 1 ? `${d.short}=${tuple[i]}` : ""))
          .filter(Boolean);
        return parts.length ? parts.join(", ") : "run 1";
      });

      const responses: ClusterResponse[] = [];
      for (let i = 0; i < scenarios.length; i++) {
        const r = await fetch(`${API}/cluster`, {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify(buildRequest(scenarios[i]!)),
        });
        const text = await r.text();
        let parsed: unknown = null;
        if (text) {
          try {
            parsed = JSON.parse(text);
          } catch {
            parsed = text;
          }
        }

        if (!r.ok) {
          const detail =
            typeof parsed === "object" &&
            parsed !== null &&
            "detail" in parsed &&
            typeof (parsed as { detail?: unknown }).detail === "string"
              ? (parsed as { detail: string }).detail
              : typeof parsed === "string"
                ? parsed
                : `Request failed with status ${r.status}`;
          throw new Error(
            scenarios.length > 1
              ? `Variant ${i + 1}/${scenarios.length} (${labels[i]}): ${detail}`
              : detail
          );
        }

        if (typeof parsed !== "object" || parsed === null) {
          throw new Error("Server returned a non-JSON success response.");
        }
        responses.push(parsed as ClusterResponse);
      }

      const axisLen = dims.filter((d) => d.values.length > 1).length;
      setSweepAxisIndex(Array.from({ length: axisLen }, () => 0));
      setBatch({ responses, labels, dims, scenarios });
    } catch (e) {
      setError(e instanceof Error ? e.message : String(e));
      setSweepAxisIndex([]);
      setBatch(null);
    } finally {
      setLoading(false);
    }
  }, [
    readScenarioFromForm,
    buildRequest,
    logAge,
    metallicity,
    distance,
    aks,
    massSampling,
    clusterMass,
    seed,
    maxStars,
    timeoutSec,
    mfAmp,
    mfPower,
    csfAmp,
    csfPower,
    csfMax,
    qPower,
    qMin,
    aAmp,
    aBreak,
    aSlope1,
    aSlope2,
    aStdSlope,
    aStdIntercept,
    evoModel,
    bseDict,
    multiplicity,
    massLimitsStr,
    powersStr,
  ]);

  // Auto-regenerate when right-panel modeling controls change.
  // We only do this after an initial run so first page load stays idle.
  useEffect(() => {
    if (!resp || filters.length < 2) return;
    const tid = window.setTimeout(() => {
      void runCluster();
    }, 250);
    return () => window.clearTimeout(tid);
    // Intentionally scoped to right-panel controls only.
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [showIso, magY, magX, extraPlotKind]);

  const filteredPoints = useMemo(() => {
    if (!resp) return null;
    const d = resp.data;
    const my = resp.mag_y_col;
    const mx = resp.mag_x_col;
    const n = d[my]?.length ?? 0;
    if (!n) return null;

    const mmin = magMin === "" ? null : Number(magMin);
    const mmax = magMax === "" ? null : Number(magMax);
    const xmin = massMin === "" ? null : Number(massMin);
    const xmax = massMax === "" ? null : Number(massMax);
    const hasMult = "isMultiple" in d;

    const x: number[] = [];
    const y: number[] = [];
    const c: number[] = [];
    /** log10(L/Lsun) for luminosity function under selected companion treatment. */
    const luminosityLogL: number[] = [];
    /** log10(M/Msun) for mass function under selected companion treatment. */
    const massLogM: number[] = [];
    /** log M and remnant/stellar phase for stacked mass function by phase. */
    const massPhasePoints: { logM: number; phase: MassFunctionPhaseKind }[] = [];
    const histData = resp.companion_hist_data;
    const useUnresolvedSystems = companionTreatment === "unresolved_systems";
    const systemMass = histData?.system_mass ?? [];
    const systemLum = histData?.system_luminosity ?? [];
    const companionSystemIdx = histData?.companion_system_idx ?? [];
    const companionMass = histData?.companion_mass ?? [];
    const companionMassCurrent = histData?.companion_mass_current ?? [];
    const companionLum = histData?.companion_luminosity ?? [];
    const companionPhase = histData?.companion_phase ?? [];
    const phaseCol = d.phase as (number | null)[] | undefined;

    const colorMode: "none" | "binarity" | "continuous" =
      cmdColorBy === "none" ? "none" : cmdColorBy === "binarity" ? "binarity" : "continuous";

    for (let i = 0; i < n; i++) {
      const yRaw = d[my]![i];
      const xRaw = d[mx]![i];
      const okCmd =
        typeof yRaw === "number" &&
        typeof xRaw === "number" &&
        Number.isFinite(yRaw) &&
        Number.isFinite(xRaw);
      const color = okCmd ? yRaw - xRaw : Number.NaN;

      const massBirth = d.mass![i];
      if (typeof massBirth !== "number") continue;
      if (xmin != null && massBirth < xmin) continue;
      if (xmax != null && massBirth > xmax) continue;
      if (singlesOnly && hasMult && d.isMultiple![i] === true) continue;

      const cmdMagOk =
        okCmd && (mmin == null || yRaw <= mmin) && (mmax == null || yRaw >= mmax);
      const includeInHist = !okCmd || cmdMagOk;

      let cv: number | null = null;
      if (cmdMagOk) {
        if (cmdColorBy === "none") {
          cv = 0;
        } else if (cmdColorBy === "binarity") {
          cv = hasMult && d.isMultiple![i] === true ? 1 : 0;
        } else if (cmdColorBy === "mass") {
          cv = massBirth;
        } else if (cmdColorBy === "teff") {
          const t = d.Teff![i];
          cv = typeof t === "number" ? t : null;
        } else if (cmdColorBy === "logg") {
          const g = d.logg![i];
          cv = typeof g === "number" ? g : null;
        } else if (cmdColorBy === "luminosity") {
          const l = d.L![i];
          cv = typeof l === "number" ? l : null;
        }
      }

      const scatterOk =
        cmdMagOk &&
        (cmdColorBy === "none" || cmdColorBy === "binarity" || cv != null);

      if (scatterOk) {
        x.push(color);
        y.push(yRaw);
        c.push(cv ?? 0);
      }

      if (!includeInHist) continue;

      const histMass = histogramMassMsun(d, i);
      const phCat = massFunctionPhaseCategory(phaseCol?.[i]);

      if (useUnresolvedSystems) {
        const mSys = systemMass[i];
        if (typeof mSys === "number" && mSys > 0 && Number.isFinite(mSys)) {
          const lm = Math.log10(mSys);
          massLogM.push(lm);
          massPhasePoints.push({ logM: lm, phase: phCat });
        }
        const lSys = systemLum[i];
        if (typeof lSys === "number" && lSys > 0 && Number.isFinite(lSys)) {
          luminosityLogL.push(Math.log10(lSys));
        }
      } else {
        const Lv = d.L![i];
        if (typeof Lv === "number" && Lv > 0 && Number.isFinite(Lv)) {
          luminosityLogL.push(Math.log10(Lv));
        }
        if (histMass != null) {
          const lm = Math.log10(histMass);
          massLogM.push(lm);
          massPhasePoints.push({ logM: lm, phase: phCat });
        }
      }
    }

    if (!useUnresolvedSystems && companionSystemIdx.length > 0) {
      for (let j = 0; j < companionSystemIdx.length; j++) {
        const si = companionSystemIdx[j];
        if (typeof si !== "number" || !Number.isInteger(si) || si < 0 || si >= n) continue;
        const yRaw = d[my]![si];
        const xRaw = d[mx]![si];
        const okCmd =
          typeof yRaw === "number" &&
          typeof xRaw === "number" &&
          Number.isFinite(yRaw) &&
          Number.isFinite(xRaw);
        const massBirth = d.mass![si];
        if (typeof massBirth !== "number") continue;
        if (xmin != null && massBirth < xmin) continue;
        if (xmax != null && massBirth > xmax) continue;
        if (singlesOnly && hasMult && d.isMultiple![si] === true) continue;

        const cmdMagOk =
          okCmd && (mmin == null || yRaw <= mmin) && (mmax == null || yRaw >= mmax);
        const includeInHist = !okCmd || cmdMagOk;
        if (!includeInHist) continue;

        const mCompBirth = companionMass[j];
        const mCompCur = companionMassCurrent[j];
        const mCompHist =
          typeof mCompCur === "number" && mCompCur > 0 && Number.isFinite(mCompCur)
            ? mCompCur
            : typeof mCompBirth === "number" && mCompBirth > 0 && Number.isFinite(mCompBirth)
              ? mCompBirth
              : null;
        if (mCompHist != null) {
          const lm = Math.log10(mCompHist);
          massLogM.push(lm);
          massPhasePoints.push({
            logM: lm,
            phase: massFunctionPhaseCategory(companionPhase[j]),
          });
        }
        const lComp = companionLum[j];
        if (typeof lComp === "number" && lComp > 0 && Number.isFinite(lComp)) {
          luminosityLogL.push(Math.log10(lComp));
        }
      }
    }
    return { x, y, c, colorMode, luminosityLogL, massLogM, massPhasePoints };
  }, [resp, magMin, magMax, massMin, massMax, singlesOnly, cmdColorBy, companionTreatment]);

  const luminosityHist = useMemo(() => {
    const logL = filteredPoints?.luminosityLogL;
    if (!logL?.length) return null;
    return buildLogLuminosityFunction(logL, LF_HIST_BINS);
  }, [filteredPoints]);

  const massHist = useMemo(() => {
    const logM = filteredPoints?.massLogM;
    if (!logM?.length) return null;
    return buildLogMassFunction(logM, LF_HIST_BINS);
  }, [filteredPoints]);

  const massHistByPhase = useMemo(() => {
    const pts = filteredPoints?.massPhasePoints;
    if (!pts?.length) return null;
    return buildStackedLogMassFunctionByPhase(pts, LF_HIST_BINS);
  }, [filteredPoints]);

  useEffect(() => {
    const el = plotRef.current;
    if (!el || !filteredPoints) return;

    const { colorMode } = filteredPoints;
    const showColorBar = colorMode !== "none";

    let marker: Record<string, unknown>;
    if (colorMode === "none") {
      marker = {
        size: 4,
        color: plotTheme.basePoint,
        showscale: false,
      };
    } else if (colorMode === "binarity") {
      marker = {
        size: 4,
        color: filteredPoints.c,
        colorscale: [
          [0, plotTheme.basePoint],
          [1, plotTheme.binaryPoint],
        ],
        showscale: true,
        colorbar: {
          title: { text: "Binarity" },
          tickvals: [0, 1],
          ticktext: ["single", "multiple"],
        },
      };
    } else {
      const colorbarTitle =
        cmdColorBy === "mass"
          ? "Mass (M⊙)"
          : cmdColorBy === "teff"
            ? "T_eff (K)"
            : cmdColorBy === "logg"
              ? "log g (cgs)"
              : "L (L⊙)";
      marker = {
        size: 4,
        color: filteredPoints.c,
        colorscale: "Viridis",
        showscale: true,
        colorbar: { title: { text: colorbarTitle } },
      };
    }

    const traces: Record<string, unknown>[] = [
      {
        type: "scattergl",
        mode: "markers",
        x: filteredPoints.x,
        y: filteredPoints.y,
        marker,
        name: "Stars (systems)",
      },
    ];

    if (showIso && resp?.isochrone) {
      traces.push({
        type: "scatter",
        mode: "lines",
        x: resp.isochrone.color,
        y: resp.isochrone.mag,
        line: { color: plotTheme.isoLine, width: 2 },
        name: "Isochrone (model track)",
      });
    }

    const layout: Record<string, unknown> = {
      paper_bgcolor: plotTheme.paperBg,
      plot_bgcolor: plotTheme.plotBg,
      font: { color: plotTheme.text },
      margin: { l: 56, r: showColorBar ? 96 : 16, t: 28, b: 48 },
      showlegend: true,
      legend: { orientation: "h", y: 1.08 },
      xaxis: {
        title: `${magY} − ${magX} (mag)`,
        gridcolor: plotTheme.grid,
        zerolinecolor: plotTheme.grid,
      },
      yaxis: {
        title: `${magY} (mag)`,
        autorange: "reversed",
        gridcolor: plotTheme.grid,
        zerolinecolor: plotTheme.grid,
      },
      title:
        resp &&
        `${resp.n_stars_returned.toLocaleString()} systems (points)` +
          (resp.subsampled ? ` — sample of ${resp.n_stars_total.toLocaleString()}` : ""),
    };

    void Plotly.react(el, traces, layout, {
      responsive: true,
      displayModeBar: true,
    });
  }, [filteredPoints, resp, showIso, magY, magX, cmdColorBy, plotTheme]);

  useEffect(() => {
    const el = lfPlotRef.current;
    if (!el) return;

    if (
      extraPlotKind !== "luminosity_function" &&
      extraPlotKind !== "mass_function" &&
      extraPlotKind !== "mass_function_by_phase"
    ) {
      void Plotly.purge(el);
      return;
    }

    const countLabel =
      companionTreatment === "unresolved_systems" ? "systems" : "objects (primary + companions)";

    if (extraPlotKind === "mass_function_by_phase") {
      const hist = massHistByPhase;
      if (!hist) {
        void Plotly.react(
          el,
          [],
          {
            paper_bgcolor: plotTheme.paperBg,
            plot_bgcolor: plotTheme.plotBg,
            font: { color: plotTheme.text },
            margin: { l: 56, r: 16, t: 36, b: 48 },
            title: {
              text: "No mass data in current sample",
              font: { size: 13 },
            },
            xaxis: { visible: false },
            yaxis: { visible: false },
          },
          { responsive: true, displayModeBar: true }
        );
        return;
      }

      const phaseColors: Record<MassFunctionPhaseKind, string> = {
        star: plotTheme.phaseMfStar,
        wd: plotTheme.phaseMfWd,
        ns: plotTheme.phaseMfNs,
        bh: plotTheme.phaseMfBh,
      };

      const traces: Record<string, unknown>[] = MASS_FUNCTION_PHASE_STACK.map((ph) => ({
        type: "bar",
        x: hist.xMid,
        y: hist.yPerDexByPhase[ph],
        width: hist.binWidth,
        name: MASS_FUNCTION_PHASE_LABELS[ph],
        marker: { color: phaseColors[ph], line: { width: 0 } },
      }));

      const subNote =
        resp?.subsampled === true
          ? ` — subsample (${hist.nUsed.toLocaleString()} in view)`
          : ` (${hist.nUsed.toLocaleString()} ${countLabel} in view)`;

      const layout: Record<string, unknown> = {
        paper_bgcolor: plotTheme.paperBg,
        plot_bgcolor: plotTheme.plotBg,
        font: { color: plotTheme.text },
        margin: { l: 60, r: 16, t: 36, b: 52 },
        barmode: "stack",
        bargap: 0,
        showlegend: true,
        legend: { orientation: "h", y: 1.06 },
        xaxis: {
          title: "log₁₀(M / M⊙)",
          gridcolor: plotTheme.grid,
          zerolinecolor: plotTheme.grid,
        },
        yaxis: {
          title: "dN / d log₁₀(M / M⊙) (per dex), stacked",
          gridcolor: plotTheme.grid,
          zerolinecolor: plotTheme.grid,
          rangemode: "tozero",
        },
        title: {
          text:
            `Mass function by phase (${companionTreatment === "unresolved_systems" ? "unresolved systems" : "individual objects"})` +
            `${subNote}`,
          font: { size: 12 },
        },
      };

      void Plotly.react(el, traces, layout, {
        responsive: true,
        displayModeBar: true,
      });
      return;
    }

    const isLuminosity = extraPlotKind === "luminosity_function";
    const hist = isLuminosity ? luminosityHist : massHist;
    if (!hist) {
      void Plotly.react(
        el,
        [],
        {
          paper_bgcolor: plotTheme.paperBg,
          plot_bgcolor: plotTheme.plotBg,
          font: { color: plotTheme.text },
          margin: { l: 56, r: 16, t: 36, b: 48 },
          title: {
            text: isLuminosity
              ? "No luminosity data in current sample"
              : "No mass data in current sample",
            font: { size: 13 },
          },
          xaxis: { visible: false },
          yaxis: { visible: false },
        },
        { responsive: true, displayModeBar: true }
      );
      return;
    }

    const traces: Record<string, unknown>[] = [
      {
        type: "bar",
        x: hist.xMid,
        y: hist.yPerDex,
        width: hist.binWidth,
        marker: { color: plotTheme.histogramBar, line: { width: 0 } },
        name: isLuminosity ? "dN / d log L" : "dN / d log M",
      },
    ];

    const subNote =
      resp?.subsampled === true
        ? ` — subsample (${hist.nUsed.toLocaleString()} in view)`
        : ` (${hist.nUsed.toLocaleString()} ${countLabel} in view)`;

    const layout: Record<string, unknown> = {
      paper_bgcolor: plotTheme.paperBg,
      plot_bgcolor: plotTheme.plotBg,
      font: { color: plotTheme.text },
      margin: { l: 60, r: 16, t: 36, b: 52 },
      showlegend: false,
      bargap: 0,
      xaxis: {
        title: isLuminosity ? "log₁₀(L / L⊙)" : "log₁₀(M / M⊙)",
        gridcolor: plotTheme.grid,
        zerolinecolor: plotTheme.grid,
      },
      yaxis: {
        title: isLuminosity
          ? "dN / d log₁₀(L / L⊙) (per dex)"
          : "dN / d log₁₀(M / M⊙) (per dex)",
        gridcolor: plotTheme.grid,
        zerolinecolor: plotTheme.grid,
        rangemode: "tozero",
      },
      title: {
        text:
          `${isLuminosity ? "Luminosity function" : "Mass function"} (${companionTreatment === "unresolved_systems" ? "unresolved systems" : "individual objects"})` +
          `${subNote}`,
        font: { size: 12 },
      },
    };

    void Plotly.react(el, traces, layout, {
      responsive: true,
      displayModeBar: true,
    });
  }, [
    extraPlotKind,
    luminosityHist,
    massHist,
    massHistByPhase,
    resp?.subsampled,
    plotTheme,
    companionTreatment,
  ]);

  useEffect(() => {
    const el = specPlotRef.current;
    if (!el) return;

    if (extraPlotKind !== "unresolved_spectrum") {
      void Plotly.purge(el);
      return;
    }

    const spec = resp?.unresolved_spectrum;
    const w = spec?.wave_A;
    const f = spec?.flux;
    if (!w?.length || !f?.length || w.length !== f.length) {
      void Plotly.react(
        el,
        [],
        {
          paper_bgcolor: plotTheme.paperBg,
          plot_bgcolor: plotTheme.plotBg,
          font: { color: plotTheme.text },
          margin: { l: 60, r: 16, t: 36, b: 52 },
          title: {
            text: spec
              ? "Spectrum payload length mismatch"
              : "Run “Generate cluster” with this plot selected (or re-run) to load spectrum",
            font: { size: 12 },
          },
          xaxis: { visible: false },
          yaxis: { visible: false },
        },
        { responsive: true, displayModeBar: true }
      );
      return;
    }

    const { x, y } = downsampleXY(w, f, SPECTRUM_PLOT_MAX_POINTS);
    if (x.length === 0) {
      void Plotly.react(
        el,
        [],
        {
          paper_bgcolor: plotTheme.paperBg,
          plot_bgcolor: plotTheme.plotBg,
          font: { color: plotTheme.text },
          margin: { l: 60, r: 16, t: 36, b: 52 },
          title: { text: "No finite flux points in spectrum", font: { size: 12 } },
          xaxis: { visible: false },
          yaxis: { visible: false },
        },
        { responsive: true, displayModeBar: true }
      );
      return;
    }

    const ymin = Math.min(...y);
    const useLogY = ymin > 0;

    const traces: Record<string, unknown>[] = [
      {
        type: "scatter",
        mode: "lines",
        x,
        y,
        line: { color: plotTheme.spectrumLine, width: 1.2 },
        name: "Fλ (summed)",
      },
    ];

    const nSys = spec.n_systems_in_spectrum;

    const layout: Record<string, unknown> = {
      paper_bgcolor: plotTheme.paperBg,
      plot_bgcolor: plotTheme.plotBg,
      font: { color: plotTheme.text },
      margin: { l: 68, r: 16, t: 40, b: spec.flux_note ? 72 : 52 },
      showlegend: false,
      title: {
        text:
          `Unresolved cluster spectrum` +
          (typeof nSys === "number" ? ` (${nSys} systems in sum)` : ""),
        font: { size: 12 },
      },
      xaxis: {
        title: "λ (Å)",
        gridcolor: plotTheme.grid,
        zerolinecolor: plotTheme.grid,
      },
      yaxis: {
        title: "Flux at Earth (see note)",
        type: useLogY ? "log" : "linear",
        gridcolor: plotTheme.grid,
        zerolinecolor: plotTheme.grid,
        exponentformat: "e",
        showexponent: "all",
      },
      annotations: spec.flux_note
        ? [
            {
              text: spec.flux_note,
              xref: "paper",
              yref: "paper",
              x: 0,
              y: -0.22,
              showarrow: false,
              xanchor: "left",
              yanchor: "top",
              font: { size: 9, color: plotTheme.note },
            },
          ]
        : [],
    };

    void Plotly.react(el, traces, layout, {
      responsive: true,
      displayModeBar: true,
    });
  }, [extraPlotKind, resp?.unresolved_spectrum, plotTheme]);

  const toggleFilter = (f: string) => {
    setFilters((prev) => {
      const toggled = prev.includes(f) ? prev.filter((x) => x !== f) : [...prev, f];
      return ensureAtLeastTwoFilters(toggled, availableFilters);
    });
  };

  const downloadFits = useCallback(async () => {
    setDownloadingFits(true);
    setError(null);
    try {
      const hasSweep = !!batch && batch.scenarios.length > 1;
      const endpoint = hasSweep ? `${API}/cluster-fits-batch` : `${API}/cluster-fits`;
      const body = hasSweep
        ? {
            requests: batch.scenarios.map((sc) => buildRequest(sc)),
            labels: batch.labels,
          }
        : buildRequest(currentScenario);
      const r = await fetch(endpoint, {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify(body),
      });
      if (!r.ok) {
        const text = await r.text();
        throw new Error(text || `FITS download failed with status ${r.status}`);
      }
      const blob = await r.blob();
      const url = window.URL.createObjectURL(blob);
      const a = document.createElement("a");
      a.href = url;
      a.download = hasSweep ? "spisea_cluster_tables_grid.zip" : "spisea_cluster_tables.zip";
      document.body.appendChild(a);
      a.click();
      a.remove();
      window.URL.revokeObjectURL(url);
    } catch (e) {
      setError(e instanceof Error ? e.message : String(e));
    } finally {
      setDownloadingFits(false);
    }
  }, [batch, buildRequest, currentScenario]);

  const downloadNotebook = useCallback(async () => {
    setDownloadingNotebook(true);
    setError(null);
    try {
      const r = await fetch(`${API}/cluster-notebook`, {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify(buildRequest(currentScenario)),
      });
      if (!r.ok) {
        const text = await r.text();
        throw new Error(text || `Notebook download failed with status ${r.status}`);
      }
      const blob = await r.blob();
      const url = window.URL.createObjectURL(blob);
      const a = document.createElement("a");
      a.href = url;
      a.download = "spisea_cluster_notebook.ipynb";
      document.body.appendChild(a);
      a.click();
      a.remove();
      window.URL.revokeObjectURL(url);
    } catch (e) {
      setError(e instanceof Error ? e.message : String(e));
    } finally {
      setDownloadingNotebook(false);
    }
  }, [buildRequest, currentScenario]);

  const setGroupChecked = (groupKey: string, checked: boolean) => {
    const g = filterGroups.find((x) => x.key === groupKey);
    if (!g) return;
    setFilters((prev) => {
      if (checked) {
        const merged = Array.from(new Set([...prev, ...g.filters]));
        return ensureAtLeastTwoFilters(merged, availableFilters);
      }
      const remove = new Set(g.filters);
      const next = prev.filter((f) => !remove.has(f));
      return ensureAtLeastTwoFilters(next, availableFilters);
    });
  };

  return (
    <div className="app-shell" style={{ gridTemplateColumns }}>
      {showPopulationPanel ? (
        <aside className="panel">
          <div className="panel-header-row">
            <h2>Population</h2>
            {wideLayout && (
              <button
                type="button"
                className="panel-collapse-btn"
                onClick={() => setPopulationOpen(false)}
                aria-label="Collapse Population panel"
                title="Collapse to side"
              >
                ‹
              </button>
            )}
          </div>
        <div className="field">
          <label>IMF preset</label>
          <select
            value={imfPreset}
            onChange={(e) => {
              const v = e.target.value;
              setImfPreset(v);
              applyImfPresetSegments(v);
            }}
          >
            {(meta?.imf_presets ?? []).map((p) => (
              <option key={p} value={p}>
                {p}
              </option>
            ))}
          </select>
        </div>
        <div
          className="disclosure-head"
          role="button"
          tabIndex={0}
          onClick={() => setImfAdvOpen((o) => !o)}
          onKeyDown={(e) => {
            if (e.key === "Enter" || e.key === " ") {
              e.preventDefault();
              setImfAdvOpen((o) => !o);
            }
          }}
        >
          <div className="disclosure-left">
            <span className="disclosure-arrow" aria-hidden>
              {imfAdvOpen ? "▼" : "▶"}
            </span>
            <span className="disclosure-title">Advanced IMF (mass limits, powers)</span>
          </div>
          <button
            type="button"
            className="btn-inline"
            onClick={(e) => {
              e.stopPropagation();
              resetImfDefaults();
            }}
          >
            Reset defaults
          </button>
        </div>
        {imfAdvOpen && (
          <>
            <div className="field">
              <label>Mass limits (comma-separated, N+1 values; use | between IMF sets)</label>
              <input
                value={massLimitsStr}
                onChange={(e) => setMassLimitsStr(e.target.value)}
              />
            </div>
            <div className="field">
              <label>
                Powers (comma-separated, N values; use | between IMF sets)
              </label>
              <input
                value={powersStr}
                onChange={(e) => setPowersStr(e.target.value)}
              />
            </div>
          </>
        )}
        <div className="field">
          <label>Multiplicity</label>
          <select
            value={multiplicity}
            onChange={(e) => {
              const v = e.target.value;
              const prev = multiplicity;
              setMultiplicity(v);
              applyMultiplicityDefaults(v);
              if (prev === "none" && v !== "none") {
                setMultAdvOpen(true);
              }
              if (v === "none") {
                setMultAdvOpen(false);
              }
            }}
          >
            {(meta?.multiplicity_kinds ?? []).map((p) => (
              <option key={p} value={p}>
                {p}
              </option>
            ))}
          </select>
        </div>
        <div
          className={`disclosure-head${multiplicity === "none" ? " disclosure-head--muted" : ""}`}
          role="button"
          tabIndex={multiplicity === "none" ? -1 : 0}
          onClick={() => {
            if (multiplicity === "none") return;
            setMultAdvOpen((o) => !o);
          }}
          onKeyDown={(e) => {
            if (multiplicity === "none") return;
            if (e.key === "Enter" || e.key === " ") {
              e.preventDefault();
              setMultAdvOpen((o) => !o);
            }
          }}
        >
          <div className="disclosure-left">
            <span className="disclosure-arrow" aria-hidden>
              {multAdvOpen ? "▼" : "▶"}
            </span>
            <span className="disclosure-title">Advanced multiplicity</span>
          </div>
          {(multiplicity === "unresolved_lu13" || multiplicity === "resolved_dk") && (
            <button
              type="button"
              className="btn-inline"
              onClick={(e) => {
                e.stopPropagation();
                applyMultiplicityDefaults(multiplicity);
              }}
            >
              Reset defaults
            </button>
          )}
        </div>
        {multAdvOpen && multiplicity === "none" && (
          <div className="field">
            <label>Select a multiplicity model above to edit its parameters.</label>
          </div>
        )}
        {multAdvOpen && multiplicity === "moedi_stefano" && (
          <div className="field">
            <label>
              MoeDiStefano uses an internal tabulated model in SPISEA; no public constructor parameters are currently exposed.
            </label>
          </div>
        )}
        {multAdvOpen && multiplicity !== "none" && multiplicity !== "moedi_stefano" && (
          <>
            <div className="field"><label>MF amp</label><input value={mfAmp} onChange={(e) => setMfAmp(e.target.value)} /></div>
            <div className="field"><label>MF power</label><input value={mfPower} onChange={(e) => setMfPower(e.target.value)} /></div>
            <div className="field"><label>CSF amp</label><input value={csfAmp} onChange={(e) => setCsfAmp(e.target.value)} /></div>
            <div className="field"><label>CSF power</label><input value={csfPower} onChange={(e) => setCsfPower(e.target.value)} /></div>
            <div className="field"><label>CSF max</label><input value={csfMax} onChange={(e) => setCsfMax(e.target.value)} /></div>
            <div className="field"><label>q power</label><input value={qPower} onChange={(e) => setQPower(e.target.value)} /></div>
            <div className="field"><label>q min</label><input value={qMin} onChange={(e) => setQMin(e.target.value)} /></div>
            <div className="checkbox-row">
              <input id="compmax" type="checkbox" checked={companionMax} onChange={(e) => setCompanionMax(e.target.checked)} />
              <label htmlFor="compmax" style={{ margin: 0 }}>Companion max cap</label>
            </div>
            {multiplicity === "resolved_dk" && (
              <>
                <div className="field"><label>a amp</label><input value={aAmp} onChange={(e) => setAAmp(e.target.value)} /></div>
                <div className="field"><label>a break</label><input value={aBreak} onChange={(e) => setABreak(e.target.value)} /></div>
                <div className="field"><label>a slope1</label><input value={aSlope1} onChange={(e) => setASlope1(e.target.value)} /></div>
                <div className="field"><label>a slope2</label><input value={aSlope2} onChange={(e) => setASlope2(e.target.value)} /></div>
                <div className="field"><label>a std slope</label><input value={aStdSlope} onChange={(e) => setAStdSlope(e.target.value)} /></div>
                <div className="field"><label>a std intercept</label><input value={aStdIntercept} onChange={(e) => setAStdIntercept(e.target.value)} /></div>
              </>
            )}
          </>
        )}
        <div className="field">
          <label>Cluster mass (M☉)</label>
          <input
            value={clusterMass}
            onChange={(e) => setClusterMass(e.target.value)}
          />
        </div>
        <div className="field">
          <label>Random seed (empty = nondeterministic)</label>
          <input value={seed} onChange={(e) => setSeed(e.target.value)} />
        </div>
        <div className="field">
          <label>Max stars returned</label>
          <input
            value={maxStars}
            onChange={(e) => setMaxStars(e.target.value)}
          />
        </div>
        <div className="field">
          <label>Server timeout (s){evoModel === "cosmic" ? " (COSMIC: 900)" : ""}</label>
          <input
            value={timeoutSec}
            onChange={(e) => setTimeoutSec(e.target.value)}
          />
        </div>
        </aside>
      ) : (
        <div className="panel-rail">
          <button
            type="button"
            className="panel-rail__expand"
            onClick={() => setPopulationOpen(true)}
            aria-label="Expand Population panel"
            title="Population"
          >
            <span className="panel-rail__chevron" aria-hidden>
              ›
            </span>
            <span className="panel-rail__vlabel">Population</span>
          </button>
        </div>
      )}

      {showIsochronePanel ? (
        <aside className="panel">
          <div className="panel-header-row">
            <h2>Isochrone / observation</h2>
            {wideLayout && (
              <button
                type="button"
                className="panel-collapse-btn"
                onClick={() => setIsochroneOpen(false)}
                aria-label="Collapse Isochrone panel"
                title="Collapse to side"
              >
                ‹
              </button>
            )}
          </div>
        <div className="field">
          <label>log₁₀ age (yr)</label>
          <input value={logAge} onChange={(e) => setLogAge(e.target.value)} />
        </div>
        <div className="field">
          <label>Metallicity [M/H]</label>
          <input
            value={metallicity}
            onChange={(e) => setMetallicity(e.target.value)}
          />
        </div>
        <div className="field">
          <label>Distance (pc)</label>
          <input
            value={distance}
            onChange={(e) => setDistance(e.target.value)}
          />
        </div>
        <div className="field">
          <label>A_Ks</label>
          <input value={aks} onChange={(e) => setAks(e.target.value)} />
        </div>
        <div className="field">
          <label>Mass sampling</label>
          <input
            value={massSampling}
            onChange={(e) => setMassSampling(e.target.value)}
          />
        </div>
        <h3>Evolution / reddening</h3>
        <div className="field">
          <label>Evolution model</label>
          <select
            value={evoModel}
            onChange={(e) => handleEvoModelChange(e.target.value)}
          >
            {(meta?.evo_models ?? []).map((p) => (
              <option key={p} value={p}>
                {EVO_MODEL_LABELS[p] ?? p}
              </option>
            ))}
          </select>
        </div>
        {evoModel === "cosmic" && (
          <div className="field">
            <label style={{ fontWeight: "normal", opacity: 0.85 }}>
              COSMIC evolves binaries directly, so a multiplicity model is
              required and the IFMR / unresolved-spectrum options are ignored.
            </label>
          </div>
        )}
        {evoModel === "cosmic" && (
          <>
            <div
              className="disclosure"
              role="button"
              tabIndex={0}
              onClick={() => setCosmicAdvOpen((o) => !o)}
              onKeyDown={(e) => {
                if (e.key === "Enter" || e.key === " ") {
                  e.preventDefault();
                  setCosmicAdvOpen((o) => !o);
                }
              }}
            >
              <div className="disclosure-left">
                <span className="disclosure-arrow" aria-hidden>
                  {cosmicAdvOpen ? "▼" : "▶"}
                </span>
                <span className="disclosure-title">COSMIC BSEDict parameters</span>
              </div>
              <button
                type="button"
                className="btn-inline"
                onClick={(e) => {
                  e.stopPropagation();
                  resetBseDictDefaults();
                }}
              >
                Reset defaults
              </button>
            </div>
            {cosmicAdvOpen && (
              <>
                <div className="checkbox-row">
                  <input
                    id="cosmic-keep-disrupted"
                    type="checkbox"
                    checked={cosmicKeepDisrupted}
                    onChange={(e) => setCosmicKeepDisrupted(e.target.checked)}
                  />
                  <label htmlFor="cosmic-keep-disrupted" style={{ margin: 0 }}>
                    keep_disrupted_companions
                  </label>
                </div>
                <div className="field">
                  <label style={{ fontWeight: "normal", opacity: 0.85 }}>
                    Scalar COSMIC fields accept comma or bracket lists for sweeps, e.g. 200, 265, 300.
                  </label>
                </div>
                {BSEDICT_GROUPS.map((group) => (
                  <div key={group.title}>
                    <h4 style={{ margin: "0.75rem 0 0.25rem" }}>{group.title}</h4>
                    {group.params.map((p) => (
                      <div className="field" key={p.key}>
                        <label>{p.label}</label>
                        <input
                          value={bseDict[p.key] ?? String(p.def)}
                          onChange={(e) =>
                            setBseDict((prev) => ({
                              ...prev,
                              [p.key]: e.target.value,
                            }))
                          }
                        />
                      </div>
                    ))}
                  </div>
                ))}
                <h4 style={{ margin: "0.75rem 0 0.25rem" }}>Array parameters (JSON)</h4>
                {BSEDICT_ARRAY_PARAMS.map((p) => (
                  <div className="field" key={p.key}>
                    <label>{p.label}</label>
                    <input
                      value={
                        bseDict[p.key] ??
                        JSON.stringify(BSEDICT_ARRAY_DEFAULTS[p.key])
                      }
                      onChange={(e) =>
                        setBseDict((prev) => ({
                          ...prev,
                          [p.key]: e.target.value,
                        }))
                      }
                    />
                  </div>
                ))}
              </>
            )}
          </>
        )}
        <div className="field">
          <label>Reddening law</label>
          <select value={redLaw} onChange={(e) => setRedLaw(e.target.value)}>
            {(meta?.red_laws ?? []).map((p) => (
              <option key={p} value={p}>
                {p}
              </option>
            ))}
          </select>
        </div>
        <div className="field">
          <label>Atmosphere model</label>
          <select value={atmFunc} onChange={(e) => setAtmFunc(e.target.value)}>
            {(meta?.atm_funcs ?? []).map((p) => (
              <option key={p} value={p}>
                {ATM_FUNC_LABELS[p] ?? p}
              </option>
            ))}
          </select>
        </div>
        <div className="field">
          <label>IFMR (initial–final mass relation)</label>
          <select value={ifmr} onChange={(e) => setIfmr(e.target.value)}>
            {ifmrOptions.map(({ value, label }) => (
              <option key={value} value={value}>
                {label}
              </option>
            ))}
          </select>
        </div>
        <h3>Filters (multi-select)</h3>
        <div className="filter-groups">
          {filterGroups.map((g) => {
            const open =
              filterGroupOpen[g.key] ?? (g.key === "other" && g.filters.length > 0);
            const nSel = g.filters.filter((f) => filters.includes(f)).length;
            const allSelected = nSel === g.filters.length;
            const noneSelected = nSel === 0;
            return (
              <div key={g.key} className="filter-group">
                <div className="filter-group-head">
                  <button
                    type="button"
                    className="filter-group-toggle"
                    onClick={() =>
                      setFilterGroupOpen((prev) => ({ ...prev, [g.key]: !open }))
                    }
                    aria-expanded={open}
                  >
                    <span className="disclosure-arrow" aria-hidden>
                      {open ? "▼" : "▶"}
                    </span>
                  </button>
                  <div className="filter-group-master">
                    <input
                      id={`grp-${g.key}`}
                      type="checkbox"
                      checked={allSelected}
                      ref={(el) => {
                        if (el) el.indeterminate = !allSelected && !noneSelected;
                      }}
                      onChange={(e) => setGroupChecked(g.key, e.target.checked)}
                    />
                    <label htmlFor={`grp-${g.key}`} className="filter-group-master-label">
                      {g.label}{" "}
                      <span className="filter-group-count">
                        ({nSel}/{g.filters.length})
                      </span>
                    </label>
                  </div>
                </div>
                {open && (
                  <div className="filter-group-body">
                    {g.filters.map((f) => (
                      <div key={f} className="checkbox-row">
                        <input
                          type="checkbox"
                          checked={filters.includes(f)}
                          onChange={() => toggleFilter(f)}
                          id={`f-${f}`}
                        />
                        <label htmlFor={`f-${f}`} style={{ margin: 0 }}>
                          {f}
                        </label>
                      </div>
                    ))}
                  </div>
                )}
              </div>
            );
          })}
        </div>
        {metaErr && <div className="error">Meta: {metaErr}</div>}
        </aside>
      ) : (
        <div className="panel-rail">
          <button
            type="button"
            className="panel-rail__expand"
            onClick={() => setIsochroneOpen(true)}
            aria-label="Expand Isochrone and observation panel"
            title="Isochrone / observation"
          >
            <span className="panel-rail__chevron" aria-hidden>
              ›
            </span>
            <span className="panel-rail__vlabel">Isochrone</span>
          </button>
        </div>
      )}

      <main
        className={[
          "cmd-panel",
          brandSweepOffset && "cmd-panel--brand-sweep-offset",
          brandSweepCompact && "cmd-panel--brand-sweep-compact",
        ]
          .filter(Boolean)
          .join(" ")}
      >
        {!brandSweepCompact && (
          <div className="brand-badge" aria-label="SPISEA branding">
            <img
              src="/SPISEA_logo_final.png"
              alt="SPISEA logo"
              className="brand-badge__logo"
            />
            <p className="brand-badge__text">
              Developed by Natasha Abrams
              <br />
              Built with support from Cursor
            </p>
          </div>
        )}
        <div className="cmd-panel-body">
          <div className="cmd-panel-main" ref={cmdPanelMainRef}>
        <div className="cmd-title-row">
          <h2 className="cmd-title-row__title">SPISEA Cluster Explorer</h2>
          <div className="cmd-title-row__actions">
            {brandSweepCompact && (
              <img
                src="/SPISEA_logo_final.png"
                alt="SPISEA"
                className="cmd-title-row__brand-mark"
              />
            )}
            <button
              type="button"
              className="theme-switch"
              onClick={() => setThemeMode((m) => (m === "dark" ? "light" : "dark"))}
              role="switch"
              aria-checked={themeMode === "light"}
              aria-label={`Switch to ${themeMode === "dark" ? "light" : "dark"} mode`}
              title={`Switch to ${themeMode === "dark" ? "light" : "dark"} mode`}
            >
              <span className="theme-switch__icon" aria-hidden>
                🌙
              </span>
              <span className="theme-switch__track" aria-hidden>
                <span className="theme-switch__thumb" />
              </span>
              <span className="theme-switch__icon" aria-hidden>
                ☀
              </span>
            </button>
          </div>
        </div>
        <p className="cmd-sweep-hint">
          Any numeric field can be a list, e.g.{" "}
          <code>[6.7, 10]</code> or <code>6.7, 10</code> for log age. IMF mass limits / powers can be a list like <code>[-0.3, -1.3, -2.3, -2.3] | [-0.3, -1.3, -1.3, -1.3]</code>
        </p>
        <div className="cmd-header">
          <div className="field">
            <label>Y magnitude</label>
            <select value={magY} onChange={(e) => setMagY(e.target.value)}>
              {filters.map((f) => (
                <option key={f} value={f}>
                  {f}
                </option>
              ))}
            </select>
          </div>
          <div className="field">
            <label>Color = Y − X</label>
            <select value={magX} onChange={(e) => setMagX(e.target.value)}>
              {filters.map((f) => (
                <option key={f} value={f}>
                  {f}
                </option>
              ))}
            </select>
          </div>
          <button
            className="primary"
            style={{ flex: "0 0 140px" }}
            disabled={loading || filters.length < 2}
            onClick={() => void runCluster()}
          >
            {loading ? "Running…" : "Generate cluster"}
          </button>
          <button
            className="primary"
            style={{ flex: "0 0 140px" }}
            disabled={downloadingFits || loading || filters.length < 2}
            onClick={() => void downloadFits()}
          >
            {downloadingFits ? "Downloading…" : "Download FITS"}
          </button>
          <button
            className="primary"
            style={{ flex: "0 0 170px" }}
            disabled={downloadingNotebook || loading || filters.length < 2}
            onClick={() => void downloadNotebook()}
          >
            {downloadingNotebook ? "Downloading…" : "Download notebook"}
          </button>
        </div>

        <div className="cmd-header">
          <div className="field">
            <label>Mass min</label>
            <input
              value={massMin}
              onChange={(e) => setMassMin(e.target.value)}
              placeholder="any"
            />
          </div>
          <div className="field">
            <label>Mass max</label>
            <input
              value={massMax}
              onChange={(e) => setMassMax(e.target.value)}
              placeholder="any"
            />
          </div>
          <div className="field">
            <label>Mag Y max (faint)</label>
            <input
              value={magMin}
              onChange={(e) => setMagMin(e.target.value)}
              placeholder="any"
            />
          </div>
          <div className="field">
            <label>Mag Y min (bright)</label>
            <input
              value={magMax}
              onChange={(e) => setMagMax(e.target.value)}
              placeholder="any"
            />
          </div>
          <div className="checkbox-row">
            <input
              id="so"
              type="checkbox"
              checked={singlesOnly}
              onChange={(e) => setSinglesOnly(e.target.checked)}
            />
            <label htmlFor="so" style={{ margin: 0 }}>
              Singles only
            </label>
          </div>
        </div>

        <div className="cmd-header cmd-header--plot-controls">
          <div className="cmd-header__left-controls">
            <div className="field">
              <label>Color points by</label>
              <select value={cmdColorBy} onChange={(e) => setCmdColorBy(e.target.value as CmdColorBy)}>
                {CMD_COLOR_BY_OPTIONS.map((o) => (
                  <option key={o.value} value={o.value}>
                    {o.label}
                  </option>
                ))}
              </select>
            </div>
            <div className="checkbox-row">
              <input
                id="iso"
                type="checkbox"
                checked={showIso}
                onChange={(e) => setShowIso(e.target.checked)}
              />
              <label htmlFor="iso" style={{ margin: 0 }}>
                Show isochrone track
              </label>
            </div>
          </div>
          <div className="cmd-header__right-controls">
            <div className="field extra-plot-picker">
              <label>Additional plot</label>
              <select
                value={extraPlotKind}
                onChange={(e) => setExtraPlotKind(e.target.value as ExtraPlotKind)}
              >
                {EXTRA_PLOT_OPTIONS.map((o) => (
                  <option key={o.value} value={o.value}>
                    {o.label}
                  </option>
                ))}
              </select>
            </div>
            {(extraPlotKind === "luminosity_function" ||
              extraPlotKind === "mass_function" ||
              extraPlotKind === "mass_function_by_phase") && (
              <div className="field extra-plot-picker">
                <label>Companion treatment (LF/MF)</label>
                <select
                  value={companionTreatment}
                  onChange={(e) => setCompanionTreatment(e.target.value as CompanionTreatment)}
                >
                  {COMPANION_TREATMENT_OPTIONS.map((o) => (
                    <option key={o.value} value={o.value}>
                      {o.label}
                    </option>
                  ))}
                </select>
              </div>
            )}
          </div>
        </div>

        {error && <div className="error">{error}</div>}
        <div className="plots-stack">
          <div className="plots-stack-row">
            <div ref={plotRef} className="plot-wrap plot-wrap--cmd" />
            <div
              ref={lfPlotRef}
              className={
                extraPlotKind === "luminosity_function" ||
                extraPlotKind === "mass_function" ||
                extraPlotKind === "mass_function_by_phase"
                  ? "plot-wrap plot-wrap--extra"
                  : "plot-wrap plot-wrap--extra plot-wrap--extra-hidden"
              }
            />
          </div>
          <div
            ref={specPlotRef}
            className={
              extraPlotKind === "unresolved_spectrum"
                ? "plot-wrap plot-wrap--spec"
                : "plot-wrap plot-wrap--spec plot-wrap--extra-hidden"
            }
          />
        </div>
          </div>

          {hasSweepRail && (
            <div className="sweep-rail" aria-label="Parameter sweep axes">
              <span className="sweep-rail-title">Sweep</span>
              <span className="sweep-rail-count">
                combo {sweepFlatIndex + 1} / {batch.responses.length}
              </span>
              <div className="sweep-axes">
                {sweepMultiDims.map((d, i) => {
                  const vi = Math.min(
                    Math.max(0, sweepAxisIndex[i] ?? 0),
                    d.values.length - 1
                  );
                  const cur = d.values[vi];
                  return (
                    <div key={String(d.key)} className="sweep-axis">
                      <label className="sweep-axis-head" htmlFor={`sweep-${String(d.key)}`}>
                        {d.short}
                      </label>
                      <input
                        id={`sweep-${String(d.key)}`}
                        type="range"
                        className="sweep-axis-range"
                        min={0}
                        max={d.values.length - 1}
                        step={1}
                        value={vi}
                        onChange={(e) => {
                          const v = Number(e.target.value);
                          setSweepAxisIndex((prev) => {
                            const next = [...prev];
                            while (next.length < sweepMultiDims.length) next.push(0);
                            next[i] = v;
                            return next;
                          });
                        }}
                        aria-valuetext={String(cur)}
                      />
                      <div className="sweep-axis-val" title={String(cur)}>
                        {cur === null ? "∅" : String(cur)}
                      </div>
                    </div>
                  );
                })}
              </div>
              <div className="sweep-rail-summary" title={batch.labels[sweepFlatIndex] ?? ""}>
                {batch.labels[sweepFlatIndex]}
              </div>
            </div>
          )}
        </div>
      </main>
    </div>
  );
}
