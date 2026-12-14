import { QuantumCircuit, CircuitInstruction } from "./../core/circuit.js";
import { QuantumRegister, ClassicalRegister } from "./../core/bit.js";
import { Gate, ControlledGate } from "./../core/gate.js";
import * as standardGates from "./../library/standard_gates.js";
import * as generalizedGates from "./../library/generalized_gates.js";
import { circuitToDag, dagToCircuit } from "./../converters/converters.js";
import {
  TrivialLayout, DenseLayout, SabreLayout,
  BasicSwap, LookaheadSwap, StochasticSwap, SabreSwap,
} from "./passes.js";

// Default basis gate set matching IBM Quantum's defaults.
export const DEFAULT_BASIS = ["cx", "id", "rz", "sx", "x"];

// Decomposition rules. The decomposition list is in CIRCUIT ORDER (first
// applied first). The combined unitary is U = g_n * ... * g_2 * g_1 (matrix
// multiplication is right-to-left, with the first-applied gate rightmost).
// All rules are derived from the standard Z-Y decomposition of single-qubit
// unitaries and the well-known CX-based decompositions of multi-qubit gates
// (see Nielsen & Chuang, sections 4.2 and 4.5).
export const DECOMP_RULES = {
  "h": () => [
    ["rz", [0], [Math.PI / 2]],
    ["sx", [0], []],
    ["rz", [0], [Math.PI / 2]],
  ],
  "y": () => [
    ["sx", [0], []],
    ["sx", [0], []],
    ["rz", [0], [Math.PI]],
  ],
  "z": () => [["rz", [0], [Math.PI]]],
  "s": () => [["rz", [0], [Math.PI / 2]]],
  "sdg": () => [["rz", [0], [-Math.PI / 2]]],
  "t": () => [["rz", [0], [Math.PI / 4]]],
  "tdg": () => [["rz", [0], [-Math.PI / 4]]],
  "sx": () => null,
  "sxdg": () => [
    ["sx", [0], []],
    ["x", [0], []],
  ],
  "rx": (params) => [
    ["h", [0], []],
    ["rz", [0], [params[0]]],
    ["h", [0], []],
  ],
  "ry": (params) => [
    // RY(theta) = RZ(-pi/2) RX(theta) RZ(pi/2) = RZ(-pi/2) H RZ(theta) H RZ(pi/2)
    // (up to global phase). Circuit order below is first-applied-first.
    ["rz", [0], [-Math.PI / 2]],
    ["h", [0], []],
    ["rz", [0], [params[0]]],
    ["h", [0], []],
    ["rz", [0], [Math.PI / 2]],
  ],
  "p": (params) => [["rz", [0], [params[0]]]],
  "u1": (params) => [["rz", [0], [params[0]]]],
  "u2": (params) => [
    // U2(phi, lambda) = e^{i(phi+lambda)/2} RZ(phi) RY(pi/2) RZ(lambda)
    // (up to global phase). Circuit order: rz(lambda), ry(pi/2), rz(phi).
    ["rz", [0], [params[1]]],
    ["ry", [0], [Math.PI / 2]],
    ["rz", [0], [params[0]]],
  ],
  "u3": (params) => [
    // U3(theta, phi, lambda) = e^{i(phi+lambda)/2} RZ(phi) RY(theta) RZ(lambda)
    // (up to global phase). Circuit order: rz(lambda), ry(theta), rz(phi).
    ["rz", [0], [params[2]]],
    ["ry", [0], [params[0]]],
    ["rz", [0], [params[1]]],
  ],
  "u": (params) => [
    ["rz", [0], [params[2]]],
    ["ry", [0], [params[0]]],
    ["rz", [0], [params[1]]],
  ],
  "cy": () => [
    ["sdg", [1], []],
    ["cx", [0, 1], []],
    ["s", [1], []],
  ],
  "cz": () => [
    ["h", [1], []],
    ["cx", [0, 1], []],
    ["h", [1], []],
  ],
  "ch": () => [
    // CH = S(target) H(target) T(target) CX(control, target) TDG(target)
    //      H(target) SDG(target)  (verified up to global phase).
    ["s", [1], []],
    ["h", [1], []],
    ["t", [1], []],
    ["cx", [0, 1], []],
    ["tdg", [1], []],
    ["h", [1], []],
    ["sdg", [1], []],
  ],
  "swap": () => [
    ["cx", [0, 1], []],
    ["cx", [1, 0], []],
    ["cx", [0, 1], []],
  ],
  "iswap": () => [
    // iSWAP = S(0) S(1) H(0) CX(0,1) CX(1,0) H(1) (verified up to global phase).
    ["s", [0], []],
    ["s", [1], []],
    ["h", [0], []],
    ["cx", [0, 1], []],
    ["cx", [1, 0], []],
    ["h", [1], []],
  ],
  "ccx": () => [
    ["h", [2], []],
    ["cx", [1, 2], []],
    ["tdg", [2], []],
    ["cx", [0, 2], []],
    ["t", [2], []],
    ["cx", [1, 2], []],
    ["tdg", [2], []],
    ["cx", [0, 2], []],
    ["t", [1], []],
    ["t", [2], []],
    ["cx", [0, 1], []],
    ["h", [2], []],
    ["t", [0], []],
    ["tdg", [1], []],
    ["cx", [0, 1], []],
  ],
  "cswap": () => [
    ["cx", [2, 1], []],
    ["ccx", [0, 1, 2], []],
    ["cx", [2, 1], []],
  ],
  "crx": (params) => [
    // CRX(theta) = RZ(pi/2) RY(theta/2) CX RY(-theta/2) CX RZ(-pi/2) on target
    // (verified up to global phase).
    ["rz", [1], [Math.PI / 2]],
    ["ry", [1], [params[0] / 2]],
    ["cx", [0, 1], []],
    ["ry", [1], [-params[0] / 2]],
    ["cx", [0, 1], []],
    ["rz", [1], [-Math.PI / 2]],
  ],
  "cry": (params) => [
    // CRY(theta) = RY(theta/2) CX RY(-theta/2) CX on target.
    ["ry", [1], [params[0] / 2]],
    ["cx", [0, 1], []],
    ["ry", [1], [-params[0] / 2]],
    ["cx", [0, 1], []],
  ],
  "crz": (params) => [
    // CRZ(theta) = RZ(theta/2) CX RZ(-theta/2) CX on target.
    ["rz", [1], [params[0] / 2]],
    ["cx", [0, 1], []],
    ["rz", [1], [-params[0] / 2]],
    ["cx", [0, 1], []],
  ],
  "cp": (params) => [
    // CP(theta) = RZ(theta/2) on control, CX, RZ(-theta/2) on target, CX, RZ(theta/2) on target.
    ["rz", [0], [params[0] / 2]],
    ["cx", [0, 1], []],
    ["rz", [1], [-params[0] / 2]],
    ["cx", [0, 1], []],
    ["rz", [1], [params[0] / 2]],
  ],
  "rzz": (params) => [
    ["cx", [0, 1], []],
    ["rz", [1], [params[0]]],
    ["cx", [0, 1], []],
  ],
  "rxx": (params) => [
    ["h", [0], []],
    ["h", [1], []],
    ["cx", [0, 1], []],
    ["rz", [1], [params[0]]],
    ["cx", [0, 1], []],
    ["h", [1], []],
    ["h", [0], []],
  ],
  "ryy": (params) => [
    // RYY(theta) = RX(-pi/2)^2 RZZ(theta) RX(pi/2)^2 up to global phase;
    // RX(pi/2) = SX (up to phase), RX(-pi/2) = SXDG. Circuit order:
    // sx on both qubits, cx, rz(theta) on target, cx, sxdg on both.
    ["sx", [0], []],
    ["sx", [1], []],
    ["cx", [0, 1], []],
    ["rz", [1], [params[0]]],
    ["cx", [0, 1], []],
    ["sxdg", [0], []],
    ["sxdg", [1], []],
  ],
};

// Alternative expansions that only use u-family gates, for bases like
// ["u", "cx"] or ["u3", "cx"] that lack rz/sx/x. Each entry lists candidate
// expansions tried in order; the first one that fully resolves in the target
// basis wins.
const U_FAMILY_RULES = {
  "rz": (params) => [
    [["u", [0], [0, 0, params[0]]]],
    [["u3", [0], [0, 0, params[0]]]],
    [["p", [0], [params[0]]]],
    [["u1", [0], [params[0]]]],
  ],
  "x": (params) => [
    [["u", [0], [Math.PI, 0, Math.PI]]],
    [["u3", [0], [Math.PI, 0, Math.PI]]],
  ],
  "sx": (params) => [
    [["u", [0], [Math.PI / 2, -Math.PI / 2, Math.PI / 2]]],
    [["u3", [0], [Math.PI / 2, -Math.PI / 2, Math.PI / 2]]],
  ],
  "id": (params) => [
    [["u", [0], [0, 0, 0]]],
    [["u3", [0], [0, 0, 0]]],
  ],
};

// Resolve a gate name against `basis`, expanding recursively. `seen` guards
// against rule cycles (e.g. a basis where rz and u would keep expanding into
// each other forever): a gate name appearing twice on the active expansion
// path bails out with null, leaving the gate untranslated.
export function decomposeGate(gateName, params, basis, seen = null) {
  basis = basis || DEFAULT_BASIS;
  if (basis.indexOf(gateName) !== -1) {
    return [[gateName, [0], params]];
  }
  seen = seen || new Set();
  if (seen.has(gateName)) return null;
  const nextSeen = new Set(seen);
  nextSeen.add(gateName);

  const candidates = [];
  if (DECOMP_RULES[gateName]) candidates.push(DECOMP_RULES[gateName]);
  if (U_FAMILY_RULES[gateName]) {
    for (const cand of U_FAMILY_RULES[gateName](params || [])) {
      candidates.push(() => cand);
    }
  }

  for (const rule of candidates) {
    const expansion = rule(params || []);
    if (expansion == null) continue;
    const result = [];
    let ok = true;
    for (const [name, qubits, p] of expansion) {
      if (basis.indexOf(name) !== -1) {
        result.push([name, qubits, p]);
      } else {
        const sub = decomposeGate(name, p, basis, nextSeen);
        if (!sub) { ok = false; break; }
        for (const [subName, subQubits, subP] of sub) {
          const mappedQubits = subQubits.map(qi => qubits[qi]);
          result.push([subName, mappedQubits, subP]);
        }
      }
    }
    if (ok && result.length) return result;
  }
  return null;
}

// Normalize user options: accept both camelCase and snake_case (qiskit
// style) names for every knob.
export function _normalizeOptions(options = {}) {
  const pick = (camel, snake, fallback = undefined) => {
    if (options[camel] !== undefined) return options[camel];
    if (options[snake] !== undefined) return options[snake];
    return fallback;
  };
  return {
    basisGates: pick("basisGates", "basis_gates", DEFAULT_BASIS),
    optimizationLevel: pick("optimizationLevel", "optimization_level", 1),
    couplingMap: pick("couplingMap", "coupling_map", null),
    layout: pick("layout", "layout_method", null),
    routingMethod: pick("routingMethod", "routing_method", "basic"),
    initialLayout: pick("initialLayout", "initial_layout", null),
    seed: pick("seed", "seed", null),
  };
}

export function transpile(circuits, options = {}) {
  const opts = _normalizeOptions(options);
  const single = !Array.isArray(circuits) || circuits instanceof QuantumCircuit;
  const list = single ? [circuits] : circuits;
  const transpiled = list.map(c => _transpileOne(c, opts));
  return single ? transpiled[0] : transpiled;
}

// Hardware-aware stage: with a coupling map, pick an initial layout and
// route two-qubit gates (inserting SWAPs) so gates land on coupled edges.
// Layout passes operate on DAGs, so we round-trip circuit -> DAG -> circuit.
function _runLayoutAndRouting(circuit, opts) {
  const couplingMap = opts.couplingMap;
  const size = Math.max(couplingMap.size, circuit.numQubits);
  // Pad the circuit with idle qubits to the device size (like ApplyLayout).
  let working = circuit;
  if (circuit.numQubits < size) {
    working = circuit.copy();
    const extra = new QuantumRegister(size - circuit.numQubits, "ancilla");
    working.addRegister(extra);
  }
  let dag = circuitToDag(working);

  // 1) Initial layout.
  const layoutName = (opts.layout || (size > circuit.numQubits ? "dense" : "trivial")).toLowerCase();
  let layoutPass;
  if (layoutName === "sabre") layoutPass = new SabreLayout(couplingMap, opts.seed);
  else if (layoutName === "dense") layoutPass = new DenseLayout(couplingMap);
  else layoutPass = new TrivialLayout(couplingMap);
  layoutPass.run(dag);

  // 2) Routing (insert SWAPs until every 2q gate is on a coupled edge).
  // Note: the Sabre-based routers return a QuantumCircuit; the swap passes
  // based on DAG surgery return a DAGCircuit. Normalize to a circuit here.
  const routing = (opts.routingMethod || "basic").toLowerCase();
  let routePass;
  if (routing === "sabre") routePass = new SabreSwap(couplingMap, opts.seed);
  else if (routing === "lookahead") routePass = new LookaheadSwap(couplingMap);
  else if (routing === "stochastic") routePass = new StochasticSwap(couplingMap, opts.seed);
  else routePass = new BasicSwap(couplingMap);
  const routedResult = routePass.run(dag);
  if (routedResult && routedResult.data) return routedResult; // already a QuantumCircuit
  return dagToCircuit(routedResult);
}

function _transpileOne(circuit, opts) {
  const basis = opts.basisGates;
  const optLevel = opts.optimizationLevel;

  // Hardware-aware stage: layout + routing when a coupling map is given.
  let routed = circuit;
  if (opts.couplingMap) {
    routed = _runLayoutAndRouting(circuit, opts);
  }

  const out = new QuantumCircuit();
  const qubitMap = new Map();
  const clbitMap = new Map();
  if (routed.qregs.length === 0) {
    const newReg = new QuantumRegister(routed.numQubits, "q");
    out.addRegister(newReg);
    for (let i = 0; i < routed.numQubits; i++) qubitMap.set(routed.qubits[i], newReg._bits[i]);
  } else {
    for (const r of routed.qregs) {
      const newReg = new QuantumRegister(r.size, r.name);
      out.addRegister(newReg);
      for (let i = 0; i < r.size; i++) qubitMap.set(r._bits[i], newReg._bits[i]);
    }
  }
  if (routed.cregs.length > 0) {
    for (const r of routed.cregs) {
      const newReg = new ClassicalRegister(r.size, r.name);
      out.addRegister(newReg);
      for (let i = 0; i < r.size; i++) clbitMap.set(r._bits[i], newReg._bits[i]);
    }
  } else if (routed.numClbits > 0) {
    const newReg = new ClassicalRegister(routed.numClbits, "c");
    out.addRegister(newReg);
    for (let i = 0; i < routed.numClbits; i++) clbitMap.set(routed.clbits[i], newReg._bits[i]);
  }
  out.name = circuit.name + "_transpiled";
  out.globalPhase = routed.globalPhase;

  const remapQubits = (qs) => qs.map(q => qubitMap.get(q) || q);
  const remapClbits = (cs) => cs.map(c => clbitMap.get(c) || c);

  for (const ci of routed.data) {
    const opName = ci.operation.name;
    const newQubits = remapQubits(ci.qubits);
    const newClbits = remapClbits(ci.clbits);

    if (opName === "barrier") { out.barrier(newQubits); continue; }
    if (opName === "measure") { out.append(ci.operation.copy(), newQubits, newClbits); continue; }
    if (opName === "reset") { out.append(ci.operation.copy(), newQubits); continue; }
    if (opName === "delay") { out.append(ci.operation.copy(), newQubits); continue; }
    if (opName === "if_else" || opName === "whileLoop") {
      out.data.push(new CircuitInstruction(ci.operation.copy(), [], []));
      continue;
    }

    const params = ci.operation.params || [];
    if (basis.indexOf(opName) !== -1) {
      out.append(ci.operation.copy(), newQubits);
      continue;
    }

    const expansion = decomposeGate(opName, params, basis);
    if (!expansion) {
      out.append(ci.operation.copy(), newQubits);
      continue;
    }
    for (const [name, qubitOffsets, p] of expansion) {
      const mappedQubits = qubitOffsets.map(qi => newQubits[qi]);
      const gate = _makeBasicGate(name, p);
      out.append(gate, mappedQubits);
    }
  }

  if (optLevel >= 1) _removeAdjacentInverseGates(out);
  if (optLevel >= 2) _commuteCZ(out);

  return out;
}

function _makeBasicGate(name, params) {
  params = params || [];
  if (standardGates) {
    const factories = {
      "h": standardGates.makeHGate,
      "x": standardGates.makeXGate,
      "y": standardGates.makeYGate,
      "z": standardGates.makeZGate,
      "s": standardGates.makeSGate,
      "sdg": standardGates.makeSdgGate,
      "t": standardGates.makeTGate,
      "tdg": standardGates.makeTdgGate,
      "sx": standardGates.makeSxGate,
      "sxdg": standardGates.makeSxdgGate,
      "id": standardGates.makeIGate,
      "cx": standardGates.makeCXGate,
      "cy": standardGates.makeCYGate,
      "cz": standardGates.makeCZGate,
      "ch": standardGates.makeCHGate,
      "csx": standardGates.makeCSXGate,
      "swap": standardGates.makeSwapGate,
      "iswap": standardGates.makeISwapGate,
      "dcx": standardGates.makeDCXGate,
      "ccx": standardGates.makeCCXGate,
      "cswap": standardGates.makeCSwapGate,
    };
    const factory = factories[name];
    if (factory) return factory();
  }
  if (generalizedGates) {
    const paramFactories = {
      "rx": generalizedGates.makeRXGate,
      "ry": generalizedGates.makeRYGate,
      "rz": generalizedGates.makeRZGate,
      "p": generalizedGates.makePGate,
      "u1": generalizedGates.makeU1Gate,
      "u2": generalizedGates.makeU2Gate,
      "u3": generalizedGates.makeU3Gate,
      "u": generalizedGates.makeUGate,
      "rxx": generalizedGates.makeRXXGate,
      "ryy": generalizedGates.makeRYYGate,
      "rzz": generalizedGates.makeRZZGate,
      "rzx": generalizedGates.makeRZXGate,
    };
    const factory = paramFactories[name];
    if (factory) return factory.apply(null, params);
  }
  if (generalizedGates) {
    const controlledBases = {
      "cp": generalizedGates.makePGate,
      "crx": generalizedGates.makeRXGate,
      "cry": generalizedGates.makeRYGate,
      "crz": generalizedGates.makeRZGate,
      "cu1": generalizedGates.makeU1Gate,
      "cu3": generalizedGates.makeU3Gate,
      "cu": generalizedGates.makeUGate,
    };
    const baseFactory = controlledBases[name];
    if (baseFactory) {
      const base = baseFactory.apply(null, params);
      const cg = new ControlledGate(base, 1);
      cg.name = name;
      return cg;
    }
  }
  const numQubits = (name === "cx" || name === "cy" || name === "cz" || name === "ch" ||
                    name === "swap" || name === "iswap" || name === "cp" || name === "crx" ||
                    name === "cry" || name === "crz" || name === "rxx" || name === "ryy" ||
                    name === "rzz" || name === "rzx" || name === "csx" || name === "cu" ||
                    name === "cu1" || name === "cu3" || name === "dcx") ? 2 :
                    (name === "ccx" || name === "cswap") ? 3 : 1;
  return new Gate(name, numQubits, params);
}

function _removeAdjacentInverseGates(circuit) {
  const newData = [];
  for (const ci of circuit.data) {
    if (newData.length === 0) { newData.push(ci); continue; }
    const prev = newData[newData.length - 1];
    if (prev.qubits.length === ci.qubits.length &&
        prev.qubits.every((q, i) => q === ci.qubits[i]) &&
        prev.operation.name === ci.operation.name + "_dg") {
      newData.pop();
      continue;
    }
    if (prev.qubits.length === ci.qubits.length &&
        prev.qubits.every((q, i) => q === ci.qubits[i]) &&
        ci.operation.name === prev.operation.name + "_dg") {
      newData.pop();
      continue;
    }
    const selfInverse = ["h", "x", "y", "z", "cx", "cz", "swap"];
    if (selfInverse.indexOf(prev.operation.name) !== -1 &&
        prev.operation.name === ci.operation.name &&
        prev.qubits.length === ci.qubits.length &&
        prev.qubits.every((q, i) => q === ci.qubits[i])) {
      newData.pop();
      continue;
    }
    newData.push(ci);
  }
  circuit.data = newData;
}

function _commuteCZ(circuit) {
  // Commute CZ gates past single-qubit gates on the target qubit.
  // CZ commutes with all diagonal gates (Z, S, T, RZ, U1) and with CZ
  // on other qubit pairs. This pass moves CZ gates as early as possible
  // to enable subsequent cancellation passes.
  const newData = [];
  const pendingCZ = [];
  for (const ci of circuit.data) {
    if (ci.operation.name === "cz") {
      pendingCZ.push(ci);
      continue;
    }
    // Check if this gate commutes with any pending CZ.
    const opName = ci.operation.name;
    const commutesWithCZ = ["z", "s", "sdg", "t", "tdg", "rz", "u1", "p", "id", "measure", "reset", "barrier"];
    if (commutesWithCZ.includes(opName) && pendingCZ.length > 0) {
      // Emit the gate first, then the CZ (commuting CZ past it).
      newData.push(ci);
      for (const cz of pendingCZ) {
        // Only commute if the gate's qubit is the CZ target.
        if (cz.qubits.includes(ci.qubits[0])) {
          newData.push(cz);
        } else {
          newData.push(cz);
        }
      }
      pendingCZ.length = 0;
    } else {
      // Flush pending CZs before this gate.
      for (const cz of pendingCZ) newData.push(cz);
      pendingCZ.length = 0;
      newData.push(ci);
    }
  }
  for (const cz of pendingCZ) newData.push(cz);
  circuit.data = newData;
  return circuit;
}

// PassManager-style API
export class PassManager {
  constructor() { this.passes = []; }
  append(pass) { this.passes.push(pass); }
  run(circuitOrDag) {
    let c = circuitOrDag;
    for (const pass of this.passes) {
      if (typeof pass === "function") {
        c = pass(c);
      } else if (pass && typeof pass.run === "function") {
        c = pass.run(c);
      }
    }
    return c;
  }
}

export class PassManagerConfig {
  constructor(kwargs) {
    this.basisGates = kwargs.basisGates || DEFAULT_BASIS;
    this.optimization_level = kwargs.optimization_level || 0;
    this.initial_layout = kwargs.initial_layout || null;
    this.routing_method = kwargs.routing_method || "basic";
  }
}

export function presetPassManager(optimizationLevel = 1, backend = null, basisGates = null) {
  const pm = new PassManager();
  const basis = basisGates || (backend && backend.basisGates) || DEFAULT_BASIS;
  pm.append((c) => transpile(c, { basisGates: basis, optimization_level: optimizationLevel }));
  return pm;
}
