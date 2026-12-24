#!/usr/bin/env node
// Node.js CLI consumer for MoonBit Airfoil (`yesuifengliu/airfoil`).
// Handles CLI parsing, strict UTF-8 / stdin IO, exclusive atomic --save output, and CI exit codes;
// all geometry, panel, boundary-layer, multi-element, ground-effect, CST/DLS, 3D wing, tolerance,
// polar, audit, and SVG/HTML logic lives in MoonBit.
'use strict';

const crypto = require('node:crypto');
const fs = require('node:fs');
const path = require('node:path');

process.stdout.on('error', (err) => {
  process.exitCode = 2;
  console.error('stdout: ' + String(err));
});

const USAGE = `Usage: node tools/airfoil.cjs <command> [source] [options]

Commands:
  benchmarks                    List built-in public aerodynamic benchmark names (15 airfoils)
  validate <source>             Parse & validate Selig/Lednicer .dat file or benchmark name
  analyze  <source> [opts]      Single-point aerodynamic solve + 6-check physics audit
  polar    <source> [opts]      Angle-of-attack polar sweep + derivatives
  cl       <source> [opts]      Inverse fixed-CL angle-of-attack solver
  diff     <base> <cand> [opts] Compare baseline vs candidate polars (CI regression gate)
  multi    <preset> [opts]      Multi-element solver (presets: slotted_flap | three_body)
  ground-effect <source> [opts] Exact method-of-images ground-effect solver (--height H/c)
  cst-fit  <source> [opts]      Kulfan CST Bernstein least-squares parameterization fit
  inverse-cp <start> <tgt> [o]  Levenberg-Marquardt DLS inverse-Cp airfoil designer
  optimize <source> [opts]      Constrained Levenberg-Marquardt DLS cruise L/D optimizer
  thin     <source> [opts]      Glauert classical thin-airfoil Fourier camber theory
  wing3d   <source> [opts]      Coupled 2D-to-3D Prandtl finite-wing lifting-line solver
  tolerance <source> [opts]     OAT manufacturing/roughness RSS + SplitMix64 Monte Carlo yield
  svg-cp   <source> [opts]      Emit raw SVG surface Cp & geometry plot
  svg-polar <source> [opts]     Emit raw SVG CL(alpha) and CL(CD) polar plots
  svg-multi <preset> [opts]     Emit raw SVG multi-element Cp & geometry plot
  svg-wing <source> [opts]      Emit raw SVG 3D finite-wing spanwise loading plot
  report   <source> [opts]      Emit standalone offline HTML5 engineering dashboard
  xfoil-pol <source> [opts]     Emit XFOIL-compatible .pol polar table

<source> may be a path to a Selig/Lednicer .dat file, '-' with --stdin,
or a built-in benchmark/NACA code (e.g. naca2412, naca23012, joukowsky_cam, cst_supercritical).

Options:
  --alpha DEG        Angle of attack in degrees (default: 0)
  --re VALUE         Reynolds number (default: 1000000)
  --mach VALUE       Freestream Mach number in [0, 0.92) (default: 0)
  --comp MODEL       incompressible | prandtl_glauert | karman_tsien
  --inviscid         Run inviscid potential-flow solver only
  --uncoupled        Run viscous BL without VII displacement coupling
  --xtr-upper X      Forced upper-surface transition x/c in [0, 1] (default: 1)
  --xtr-lower X      Forced lower-surface transition x/c in [0, 1] (default: 1)
  --ncrit VAL        Drela e^N critical amplification factor (default: 9.0)
  --transition MOD   Transition model: en | michel (default: en)
  --alpha-start DEG  Polar sweep start angle (default: -4)
  --alpha-end DEG    Polar sweep end angle (default: 12)
  --alpha-step DEG   Polar sweep step (default: 2)
  --target-cl VAL    Target lift coefficient for 'cl' or 'optimize'
  --panels N         Panel count for parametric generation or repaneling
  --flap-deg DEG     Plain or slotted flap deflection in degrees (+ down)
  --flap-hinge X     Plain flap hinge chord fraction x/c (default: 0.75)
  --slat-deg DEG     Leading-edge slat deflection for 'multi three_body' (default: -22)
  --height H/C       Quarter-chord height over chord for 'ground-effect' (default: 0.35)
  --order N          Kulfan CST Bernstein order (default: 6 for cst-fit, 4 for optimize)
  --min-thickness T  Minimum structural t/c constraint for 'optimize' (default: 0.10)
  --max-cm VAL       Maximum |Cm_c/4| constraint for 'optimize' (default: 0.15)
  --max-iter N       Optimizer iteration limit (default: 8)
  --planform TYPE    3D wing planform: tapered | elliptic (default: tapered)
  --span B           3D wing span (default: 10.0)
  --root-chord CR    3D wing root chord (default: 1.5)
  --tip-chord CT     3D wing tip chord for tapered planform (default: 0.75)
  --twist-deg DEG    3D wingtip geometric twist / washout in degrees (default: 0)
  --terms N          Prandtl lifting-line odd Fourier terms (default: 25)
  --trials N         SplitMix64 Monte Carlo trial count (default: 25)
  --seed INT         Deterministic SplitMix64 seed integer (default: 1337)
  --min-ld VAL       Minimum L/D qualification spec for 'tolerance' yield
  --tol-cl VAL       Diff gate CL tolerance (default: 0.02)
  --tol-cd VAL       Diff gate CD tolerance (default: 0.002)
  --tol-cm VAL       Diff gate CM tolerance (default: 0.01)
  --audit-gate       Exit 3 if 6-check physics audit fails
  --save PATH        Atomically create output file at PATH (refuses to overwrite existing file)
  --stdin            Read <source> coordinate text from standard input when source is '-'
  --help             Show this message (requires no compiled build)

Exit codes: 0 success/pass; 2 argument/UTF-8/IO/parse/solver/EEXIST error; 3 audit or diff gate failure.
Build first: moon build --target js --release`;

function readUtf8Strict(filePath, label) {
  const bytes = fs.readFileSync(filePath);
  const text = bytes.toString('utf8');
  if (!Buffer.from(text, 'utf8').equals(bytes)) {
    throw new Error('Invalid UTF-8 in ' + label);
  }
  return text;
}

function readStdinStrict() {
  const bytes = fs.readFileSync(0);
  const text = bytes.toString('utf8');
  if (!Buffer.from(text, 'utf8').equals(bytes)) {
    throw new Error('Invalid UTF-8 in stdin input');
  }
  return text;
}

function writeFileExclusiveAtomic(destPath, content) {
  const absDest = path.resolve(destPath);
  const dir = path.dirname(absDest);
  const base = path.basename(absDest);
  if (!fs.existsSync(dir)) {
    throw new Error('Output directory does not exist: ' + dir);
  }
  if (fs.existsSync(absDest)) {
    throw new Error('Refusing to overwrite existing output file (EEXIST): ' + destPath);
  }
  const tmpName = '.' + base + '.' + process.pid + '.' + crypto.randomBytes(6).toString('hex') + '.tmp';
  const tmpPath = path.join(dir, tmpName);
  let fd = null;
  try {
    fd = fs.openSync(tmpPath, 'wx', 0o600);
    const buf = Buffer.from(content, 'utf8');
    let offset = 0;
    while (offset < buf.length) {
      offset += fs.writeSync(fd, buf, offset, buf.length - offset);
    }
    fs.fsyncSync(fd);
    fs.closeSync(fd);
    fd = null;
    fs.linkSync(tmpPath, absDest);
  } finally {
    if (fd !== null) {
      try { fs.closeSync(fd); } catch (_) {}
    }
    try { fs.unlinkSync(tmpPath); } catch (_) {}
  }
}

function emitOutput(content, savePath, addNewline) {
  const full = addNewline && !content.endsWith('\n') ? content + '\n' : content;
  if (savePath) {
    writeFileExclusiveAtomic(savePath, full);
  } else {
    process.stdout.write(full);
  }
}

function loadSource(arg, useStdin) {
  if (useStdin && arg === '-') {
    return readStdinStrict();
  }
  if (fs.existsSync(arg) && fs.statSync(arg).isFile()) {
    return readUtf8Strict(arg, arg);
  }
  if (!arg.includes('/') && !arg.includes('\\') && !arg.endsWith('.dat')) {
    return arg;
  }
  return readUtf8Strict(arg, arg);
}

function parseNumber(val, flag) {
  const n = Number(val);
  if (!Number.isFinite(n)) throw new Error('Expected finite number after ' + flag);
  return n;
}

function loadCore() {
  const corePath = path.join(__dirname, '../_build/js/release/build/js/js.js');
  if (!fs.existsSync(corePath)) {
    throw new Error('Compiled JS core missing: run `moon build --target js --release`');
  }
  return require(corePath);
}

try {
  const args = process.argv.slice(2);
  if (args.length === 0 || (args.length === 1 && (args[0] === '--help' || args[0] === '-h'))) {
    console.log(USAGE);
    process.exitCode = args.length === 0 ? 2 : 0;
  } else {
    const cmd = args[0];
    const positional = [];
    const opts = {};
    let useStdin = false;
    let auditGate = false;
    let savePath = null;

    for (let i = 1; i < args.length; i++) {
      const a = args[i];
      if (a === '--help' || a === '-h') {
        console.log(USAGE);
        process.exit(0);
      } else if (a === '--inviscid') {
        opts.viscous = false;
      } else if (a === '--uncoupled') {
        opts.coupled = false;
      } else if (a === '--stdin') {
        useStdin = true;
      } else if (a === '--audit-gate') {
        auditGate = true;
      } else if (a === '--save') {
        savePath = args[++i];
        if (!savePath) throw new Error('Expected file path after --save');
      } else if (a === '--alpha') {
        opts.alpha_deg = parseNumber(args[++i], a);
      } else if (a === '--re') {
        opts.reynolds = parseNumber(args[++i], a);
      } else if (a === '--mach') {
        opts.mach = parseNumber(args[++i], a);
      } else if (a === '--comp') {
        opts.compressibility = args[++i];
      } else if (a === '--xtr-upper') {
        opts.xtr_upper = parseNumber(args[++i], a);
      } else if (a === '--xtr-lower') {
        opts.xtr_lower = parseNumber(args[++i], a);
      } else if (a === '--ncrit') {
        opts.ncrit = parseNumber(args[++i], a);
      } else if (a === '--transition') {
        opts.transition_model = args[++i];
      } else if (a === '--alpha-start') {
        opts.alpha_start_deg = parseNumber(args[++i], a);
      } else if (a === '--alpha-end') {
        opts.alpha_end_deg = parseNumber(args[++i], a);
      } else if (a === '--alpha-step') {
        opts.alpha_step_deg = parseNumber(args[++i], a);
      } else if (a === '--target-cl') {
        opts.target_cl = parseNumber(args[++i], a);
      } else if (a === '--panels') {
        opts.n_panels = parseNumber(args[++i], a);
      } else if (a === '--flap-deg') {
        opts.flap_deg = parseNumber(args[++i], a);
      } else if (a === '--flap-hinge') {
        opts.flap_hinge_x = parseNumber(args[++i], a);
      } else if (a === '--slat-deg') {
        opts.slat_deg = parseNumber(args[++i], a);
      } else if (a === '--height') {
        opts.height_over_chord = parseNumber(args[++i], a);
      } else if (a === '--order') {
        opts.order = parseNumber(args[++i], a);
      } else if (a === '--min-thickness') {
        opts.min_thickness = parseNumber(args[++i], a);
      } else if (a === '--max-cm') {
        opts.max_abs_cm = parseNumber(args[++i], a);
      } else if (a === '--max-iter') {
        opts.max_iter = parseNumber(args[++i], a);
      } else if (a === '--planform') {
        opts.planform = args[++i];
      } else if (a === '--span') {
        opts.span = parseNumber(args[++i], a);
      } else if (a === '--root-chord') {
        opts.root_chord = parseNumber(args[++i], a);
      } else if (a === '--tip-chord') {
        opts.tip_chord = parseNumber(args[++i], a);
      } else if (a === '--twist-deg') {
        opts.twist_deg = parseNumber(args[++i], a);
      } else if (a === '--terms') {
        opts.n_terms = parseNumber(args[++i], a);
      } else if (a === '--trials') {
        opts.n_trials = parseNumber(args[++i], a);
      } else if (a === '--seed') {
        opts.seed = parseNumber(args[++i], a);
      } else if (a === '--min-ld') {
        opts.min_ld = parseNumber(args[++i], a);
      } else if (a === '--tol-cl') {
        opts.tol_cl = parseNumber(args[++i], a);
      } else if (a === '--tol-cd') {
        opts.tol_cd = parseNumber(args[++i], a);
      } else if (a === '--tol-cm') {
        opts.tol_cm = parseNumber(args[++i], a);
      } else if (a === '--tol-rms') {
        opts.tol_rms = parseNumber(args[++i], a);
      } else if (a.startsWith('--')) {
        throw new Error('Unknown option: ' + a);
      } else {
        positional.push(a);
      }
    }

    const core = loadCore();
    const optsJson = JSON.stringify(opts);

    if (cmd === 'benchmarks') {
      emitOutput(core.benchmarks_json(), savePath, true);
    } else if (cmd === 'validate') {
      if (positional.length !== 1) throw new Error('validate requires 1 <source>');
      const src = loadSource(positional[0], useStdin);
      const out = core.validate_dat_json(src);
      emitOutput(out, savePath, true);
      const payload = JSON.parse(out);
      if (!payload.ok) process.exitCode = 2;
      else if (!payload.validation.valid) process.exitCode = 3;
    } else if (cmd === 'analyze') {
      if (positional.length !== 1) throw new Error('analyze requires 1 <source>');
      const src = loadSource(positional[0], useStdin);
      const out = core.analyze_json(src, optsJson);
      emitOutput(out, savePath, true);
      const payload = JSON.parse(out);
      if (!payload.ok) process.exitCode = 2;
      else if (auditGate && !payload.audit.all_passed) process.exitCode = 3;
    } else if (cmd === 'polar') {
      if (positional.length !== 1) throw new Error('polar requires 1 <source>');
      const src = loadSource(positional[0], useStdin);
      const out = core.polar_json(src, optsJson);
      emitOutput(out, savePath, true);
      if (!JSON.parse(out).ok) process.exitCode = 2;
    } else if (cmd === 'cl') {
      if (positional.length !== 1) throw new Error('cl requires 1 <source>');
      const src = loadSource(positional[0], useStdin);
      const out = core.solve_cl_json(src, optsJson);
      emitOutput(out, savePath, true);
      const payload = JSON.parse(out);
      if (!payload.ok) process.exitCode = 2;
      else if (auditGate && !payload.audit.all_passed) process.exitCode = 3;
    } else if (cmd === 'diff') {
      if (positional.length !== 2) throw new Error('diff requires <baseline> <candidate>');
      const baseSrc = loadSource(positional[0], false);
      const candSrc = loadSource(positional[1], useStdin);
      const out = core.compare_json(baseSrc, candSrc, optsJson);
      emitOutput(out, savePath, true);
      const payload = JSON.parse(out);
      if (!payload.ok) process.exitCode = 2;
      else if (!payload.diff.passed) process.exitCode = 3;
    } else if (cmd === 'multi') {
      if (positional.length !== 1) throw new Error('multi requires 1 <preset>');
      const out = core.multi_element_json(positional[0], optsJson);
      emitOutput(out, savePath, true);
      if (!JSON.parse(out).ok) process.exitCode = 2;
    } else if (cmd === 'ground-effect') {
      if (positional.length !== 1) throw new Error('ground-effect requires 1 <source>');
      const src = loadSource(positional[0], useStdin);
      const out = core.ground_effect_json(src, optsJson);
      emitOutput(out, savePath, true);
      if (!JSON.parse(out).ok) process.exitCode = 2;
    } else if (cmd === 'cst-fit') {
      if (positional.length !== 1) throw new Error('cst-fit requires 1 <source>');
      const src = loadSource(positional[0], useStdin);
      const out = core.cst_fit_json(src, optsJson);
      emitOutput(out, savePath, true);
      if (!JSON.parse(out).ok) process.exitCode = 2;
    } else if (cmd === 'inverse-cp') {
      if (positional.length !== 2) throw new Error('inverse-cp requires <start> <target>');
      const startSrc = loadSource(positional[0], false);
      const targetSrc = loadSource(positional[1], useStdin);
      const out = core.inverse_cp_json(startSrc, targetSrc, optsJson);
      emitOutput(out, savePath, true);
      if (!JSON.parse(out).ok) process.exitCode = 2;
    } else if (cmd === 'optimize') {
      if (positional.length !== 1) throw new Error('optimize requires 1 <source>');
      const src = loadSource(positional[0], useStdin);
      const out = core.optimize_ld_json(src, optsJson);
      emitOutput(out, savePath, true);
      const payload = JSON.parse(out);
      if (!payload.ok) process.exitCode = 2;
      else if (auditGate && !payload.optimization.audit_passed) process.exitCode = 3;
    } else if (cmd === 'thin') {
      if (positional.length !== 1) throw new Error('thin requires 1 <source>');
      const src = loadSource(positional[0], useStdin);
      const out = core.thin_airfoil_json(src, optsJson);
      emitOutput(out, savePath, true);
      if (!JSON.parse(out).ok) process.exitCode = 2;
    } else if (cmd === 'wing3d') {
      if (positional.length !== 1) throw new Error('wing3d requires 1 <source>');
      const src = loadSource(positional[0], useStdin);
      const out = core.wing3d_json(src, optsJson);
      emitOutput(out, savePath, true);
      if (!JSON.parse(out).ok) process.exitCode = 2;
    } else if (cmd === 'tolerance') {
      if (positional.length !== 1) throw new Error('tolerance requires 1 <source>');
      const src = loadSource(positional[0], useStdin);
      const out = core.tolerance_json(src, optsJson);
      emitOutput(out, savePath, true);
      if (!JSON.parse(out).ok) process.exitCode = 2;
    } else if (cmd === 'svg-cp') {
      if (positional.length !== 1) throw new Error('svg-cp requires 1 <source>');
      const src = loadSource(positional[0], useStdin);
      const payload = JSON.parse(core.svg_cp_json(src, optsJson));
      if (!payload.ok) {
        console.error(payload.error);
        process.exitCode = 2;
      } else {
        emitOutput(payload.svg, savePath, false);
      }
    } else if (cmd === 'svg-polar') {
      if (positional.length !== 1) throw new Error('svg-polar requires 1 <source>');
      const src = loadSource(positional[0], useStdin);
      const payload = JSON.parse(core.svg_polar_json(src, optsJson));
      if (!payload.ok) {
        console.error(payload.error);
        process.exitCode = 2;
      } else {
        emitOutput(payload.svg, savePath, false);
      }
    } else if (cmd === 'svg-multi') {
      if (positional.length !== 1) throw new Error('svg-multi requires 1 <preset>');
      const payload = JSON.parse(core.svg_multi_json(positional[0], optsJson));
      if (!payload.ok) {
        console.error(payload.error);
        process.exitCode = 2;
      } else {
        emitOutput(payload.svg, savePath, false);
      }
    } else if (cmd === 'svg-wing') {
      if (positional.length !== 1) throw new Error('svg-wing requires 1 <source>');
      const src = loadSource(positional[0], useStdin);
      const payload = JSON.parse(core.svg_wing_json(src, optsJson));
      if (!payload.ok) {
        console.error(payload.error);
        process.exitCode = 2;
      } else {
        emitOutput(payload.svg, savePath, false);
      }
    } else if (cmd === 'report') {
      if (positional.length !== 1) throw new Error('report requires 1 <source>');
      const src = loadSource(positional[0], useStdin);
      const payload = JSON.parse(core.html_report_json(src, optsJson));
      if (!payload.ok) {
        console.error(payload.error);
        process.exitCode = 2;
      } else {
        emitOutput(payload.html, savePath, false);
        if (auditGate && !payload.audit.all_passed) process.exitCode = 3;
      }
    } else if (cmd === 'xfoil-pol') {
      if (positional.length !== 1) throw new Error('xfoil-pol requires 1 <source>');
      const src = loadSource(positional[0], useStdin);
      const payload = JSON.parse(core.xfoil_polar_json(src, optsJson));
      if (!payload.ok) {
        console.error(payload.error);
        process.exitCode = 2;
      } else {
        emitOutput(payload.polar_text, savePath, false);
      }
    } else {
      throw new Error('Unknown command: ' + cmd);
    }
  }
} catch (err) {
  console.error(String(err));
  process.exitCode = 2;
}
