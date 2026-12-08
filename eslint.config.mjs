// Dashboard scripts (cryodrgn/dashboard/static/js, bundles excepted).
//
// Every script: no undefined names, unreachable code, repeated else-if tests or catch
// blocks that only rethrow. A name another script defines must be listed in moduleGlobals,
// so a function that is called outside the block declaring it, or a variable whose `var`
// was dropped while an assignment stayed, fails here instead of in the browser.
//
// Unused variables and empty blocks are errors too, except in the files of legacyWarn,
// which had such findings before this hook existed and have not been cleaned yet.

const browserGlobals = {
  window: "readonly",
  document: "readonly",
  console: "readonly",
  Plotly: "readonly",
  fetch: "readonly",
  URL: "readonly",
  URLSearchParams: "readonly",
  FormData: "readonly",
  Blob: "readonly",
  File: "readonly",
  FileReader: "readonly",
  AbortController: "readonly",
  TextDecoder: "readonly",
  TextEncoder: "readonly",
  requestAnimationFrame: "readonly",
  cancelAnimationFrame: "readonly",
  requestIdleCallback: "readonly",
  setTimeout: "readonly",
  clearTimeout: "readonly",
  setInterval: "readonly",
  clearInterval: "readonly",
  navigator: "readonly",
  location: "readonly",
  history: "readonly",
  localStorage: "readonly",
  sessionStorage: "readonly",
  Image: "readonly",
  HTMLElement: "readonly",
  Event: "readonly",
  CustomEvent: "readonly",
  MutationObserver: "readonly",
  ResizeObserver: "readonly",
  IntersectionObserver: "readonly",
  getComputedStyle: "readonly",
  alert: "readonly",
  confirm: "readonly",
  atob: "readonly",
  btoa: "readonly",
  structuredClone: "readonly",
  queueMicrotask: "readonly",
  performance: "readonly",
  crypto: "readonly",
  WeakMap: "readonly",
  Map: "readonly",
  Set: "readonly",
  Promise: "readonly",
  Symbol: "readonly",
  Intl: "readonly",
  Float16Array: "readonly",
};

// Objects the scripts hand to one another through `window`. A page's template loads the
// scripts that define the ones its page script uses.
const moduleGlobals = {
  CryoCcLegendPrimitives: "readonly",
  CryoColorCovariateLegend: "readonly",
  CryoCovariatePklLoader: "readonly",
  CryoCovariateSelects: "readonly",
  CryoDashModal: "readonly",
  CryoDashboardIcons: "readonly",
  CryoDirectTraceUiState: "readonly",
  CryoFigureColumns: "readonly",
  CryoFileBrowser: "readonly",
  CryoPagePending: "readonly",
  CryoPlotlyArrays: "readonly",
  CryoResizeObserverUtils: "readonly",
  CryoTrajectoryPath: "readonly",
  CryoTrajectoryPathMutations: "readonly",
  CryoTrajectoryRenderingHeap: "readonly",
  CryoTrajectorySession: "readonly",
  CryoTrajectoryVolumeDisplay: "readonly",
  CryoTrajectoryVolumeStateUtils: "readonly",
  CryoVolume3dUtils: "readonly",
};

const legacyWarn = [
  "cryodrgn/dashboard/static/js/color_covariate_legend.js",
  "cryodrgn/dashboard/static/js/cryo_button_autofit.js",
  "cryodrgn/dashboard/static/js/cryo_dash_shell.js",
  "cryodrgn/dashboard/static/js/landscape_volpca.js",
  "cryodrgn/dashboard/static/js/latent3d_landscape_vol_animations.js",
  "cryodrgn/dashboard/static/js/trajectory_path.js",
  "cryodrgn/dashboard/static/js/trajectory_volume_display.js",
];

const scripts = ["cryodrgn/dashboard/static/js/**/*.js"];
const languageOptions = {
  ecmaVersion: 2022,
  sourceType: "script",
  globals: { ...browserGlobals, ...moduleGlobals },
};
const unusedVars = { vars: "all", args: "none", caughtErrors: "none" };

export default [
  {
    ignores: ["cryodrgn/dashboard/static/js/**/*.bundle.js"],
  },
  {
    files: scripts,
    languageOptions,
    rules: {
      "no-undef": "error",
      "no-unreachable": "error",
      "no-dupe-else-if": "error",
      "no-useless-catch": "error",
    },
  },
  {
    files: scripts,
    ignores: legacyWarn,
    rules: {
      "no-unused-vars": ["error", unusedVars],
      "no-empty": "error",
    },
  },
  {
    files: legacyWarn,
    rules: {
      "no-unused-vars": ["warn", unusedVars],
      "no-empty": "warn",
    },
  },
];
