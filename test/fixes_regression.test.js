// Regression tests for the v1.4.0 fixes. Each test corresponds to a bug
// found and fixed in this release.
import * as K from "../src/index.js";
import { ComplexMatrix, Complex } from "../src/math/linalg.js";

describe("v1.4.0 regression tests", () => {
  test("eigh: correct eigenvalues and eigenvectors for Hermitian matrices", () => {
    // Z + 0.5X has eigenvalues ±sqrt(1.25)
    const h = K.SparsePauliOp.fromList([["Z", 1.0], ["X", 0.5]]);
    const { eigenvalues, eigenvectors } = h.toMatrix().eigh();
    expect(eigenvalues[0]).toBeCloseTo(-Math.sqrt(1.25), 8);
    expect(eigenvalues[1]).toBeCloseTo(Math.sqrt(1.25), 8);
    // A v = lambda v
    const m = h.toMatrix();
    for (let j = 0; j < 2; j++) {
      for (let i = 0; i < 2; i++) {
        const av = m.get(i, 0).mul(eigenvectors.get(0, j)).add(m.get(i, 1).mul(eigenvectors.get(1, j)));
        expect(av.re).toBeCloseTo(eigenvalues[j] * eigenvectors.get(i, j).re, 8);
        expect(av.im).toBeCloseTo(eigenvalues[j] * eigenvectors.get(i, j).im, 8);
      }
    }
    // complex Hermitian case: Z - Y
    const m2 = K.SparsePauliOp.fromList([["Z", 1.0], ["Y", -1.0]]).toMatrix();
    const ev2 = m2.eigh().eigenvalues;
    expect(ev2[0]).toBeCloseTo(-Math.SQRT2, 8);
    expect(ev2[1]).toBeCloseTo(Math.SQRT2, 8);
    // sorted ascending
    const h3 = K.SparsePauliOp.fromList([["II", 1], ["XX", 1], ["YY", 1]]).toMatrix();
    const ev3 = h3.eigh().eigenvalues;
    for (let i = 1; i < ev3.length; i++) expect(ev3[i] >= ev3[i - 1]).toBe(true);
  });

  test("RY gate follows the qiskit sign convention", () => {
    const qc = new K.QuantumCircuit(1);
    qc.ry(Math.PI / 2, 0);
    const sv = K.Statevector.fromCircuit(qc);
    expect(sv.data.data[0].re).toBeCloseTo(Math.SQRT1_2, 10);
    expect(sv.data.data[1].re).toBeCloseTo(Math.SQRT1_2, 10);
    // ry(theta)|0> = cos(theta/2)|0> + sin(theta/2)|1>
    const qc2 = new K.QuantumCircuit(1);
    qc2.ry(2 * Math.asin(0.5), 0);
    const sv2 = K.Statevector.fromCircuit(qc2);
    expect(sv2.data.data[1].re).toBeCloseTo(0.5, 10);
  });

  test("execute() runs a circuit and returns counts", () => {
    const qc = new K.QuantumCircuit(1, 1);
    qc.x(0); qc.measure(0, 0);
    const r = K.execute(qc, { shots: 32 });
    expect(r.getCounts().get("1")).toBe(32);
  });

  test("transpile translates to a u/cx basis", () => {
    const qc = new K.QuantumCircuit(2, 2);
    qc.h(0); qc.cx(0, 1); qc.measure([0, 1], [0, 1]);
    const t = K.transpile(qc, { basisGates: ["u", "cx"] });
    const ops = t.countOps();
    expect(ops.h).toBeUndefined();
    expect(ops.u).toBeGreaterThan(0);
    expect(ops.cx).toBe(1);
  });

  test("transpile accepts snake_case and camelCase options", () => {
    const qc = new K.QuantumCircuit(2, 2);
    qc.h(0); qc.cx(0, 1); qc.measure([0, 1], [0, 1]);
    const camel = K.transpile(qc, { basisGates: ["u", "cx"], optimizationLevel: 1 });
    const snake = K.transpile(qc, { basis_gates: ["u", "cx"], optimization_level: 1 });
    expect(camel.countOps()).toEqual(snake.countOps());
  });

  test("transpile routes with a coupling map", () => {
    const qc = new K.QuantumCircuit(3, 3);
    qc.cx(0, 2); qc.h(0); qc.measure([0, 1, 2], [0, 1, 2]);
    const cm = new K.CouplingMap([[0, 1], [1, 2]]);
    for (const method of ["basic", "lookahead", "stochastic", "sabre"]) {
      const t = K.transpile(qc, { couplingMap: cm, routingMethod: method });
      for (const ci of t.data) {
        if (ci.operation.numQubits === 2) {
          const i = t.qubits.indexOf(ci.qubits[0]);
          const j = t.qubits.indexOf(ci.qubits[1]);
          expect(cm.hasEdge(i, j)).toBe(true);
        }
      }
      const counts = K.simulate(t, 256).getCounts().toDict();
      const keys = Object.keys(counts);
      expect(keys.every(k => k === "000" || k === "001")).toBe(true);
    }
  });

  test("CouplingMap.hasEdge is undirected", () => {
    const cm = new K.CouplingMap([[0, 1]]);
    expect(cm.hasEdge(0, 1)).toBe(true);
    expect(cm.hasEdge(1, 0)).toBe(true);
    expect(cm.hasEdge(0, 2)).toBe(false);
  });

  test("bindParameters accepts positional arrays and assignParameters alias", () => {
    const qc = new K.QuantumCircuit(1);
    const theta = new K.Parameter("theta");
    qc.ry(theta, 0);
    const bound = qc.assignParameters([0.5]);
    const sv = K.Statevector.fromCircuit(bound);
    expect(sv.data.data[1].re).toBeCloseTo(Math.sin(0.25), 10);
    // Parameter-object keys also work
    const bound2 = qc.bindParameters({ [theta]: 0.5 });
    const sv2 = K.Statevector.fromCircuit(bound2);
    expect(sv2.data.data[1].re).toBeCloseTo(Math.sin(0.25), 10);
  });

  test("Estimator V1 accepts qiskit-style positional parameter values", () => {
    const qc = new K.QuantumCircuit(1);
    const theta = new K.Parameter("theta");
    qc.ry(theta, 0);
    const est = new K.Estimator();
    const h = K.SparsePauliOp.fromList([["Z", 1]]);
    const res = est.run([qc], [h], [[0.5]]);
    expect(Number(res.values[0].re !== undefined ? res.values[0].re : res.values[0]))
      .toBeCloseTo(Math.cos(0.5), 8);
  });

  test("EstimatorV2/SamplerV2 accept object PUBs and expose .data", () => {
    const qc = new K.QuantumCircuit(2, 2);
    qc.h(0); qc.cx(0, 1); qc.measure([0, 1], [0, 1]);
    const s = new K.SamplerV2();
    const r1 = s.run([{ circuit: qc, shots: 128 }]);
    expect(r1.results[0].data.counts).toBeDefined();
    const r2 = s.run([[qc, null, 128]]);
    expect(r2.results[0].data.counts).toBeDefined();

    const qcp = new K.QuantumCircuit(1);
    const theta = new K.Parameter("theta");
    qcp.ry(theta, 0);
    const est = new K.EstimatorV2();
    const h = K.SparsePauliOp.fromList([["Z", 1]]);
    const e1 = est.run([[qcp, h, [[0.5]]]]);
    expect(e1.results[0].data.evs[0]).toBeCloseTo(Math.cos(0.5), 8);
    const e2 = est.run([{ circuit: qcp, observables: h, parameterValues: [[0.5]] }]);
    expect(e2.results[0].evs[0]).toBeCloseTo(Math.cos(0.5), 8);
  });

  test("StabilizerState can be built from a QuantumCircuit", () => {
    const qc = new K.QuantumCircuit(2);
    qc.h(0); qc.cx(0, 1);
    const ss = new K.StabilizerState(qc);
    expect(ss.numQubits).toBe(2);
    const probs = ss.probabilities();
    expect(probs[0]).toBeCloseTo(0.5, 8);
    expect(probs[3]).toBeCloseTo(0.5, 8);
  });

  test("Statevector.fromInstruction accepts circuits", () => {
    const qc = new K.QuantumCircuit(2);
    qc.h(0); qc.cx(0, 1);
    const sv = K.Statevector.fromInstruction(qc);
    expect(sv.probabilities()[0]).toBeCloseTo(0.5, 10);
    expect(sv.probabilities()[3]).toBeCloseTo(0.5, 10);
  });

  test("DensityMatrix.fromInstruction accepts circuits", () => {
    const qc = new K.QuantumCircuit(2);
    qc.h(0); qc.cx(0, 1);
    const dm = K.DensityMatrix.fromInstruction(qc);
    expect(Number(dm.purity())).toBeCloseTo(1, 10);
  });

  test("Statevector.expectationValue accepts Pauli, SparsePauliOp and qargs", () => {
    const qc = new K.QuantumCircuit(2);
    qc.h(0); qc.cx(0, 1);
    const sv = K.Statevector.fromCircuit(qc);
    expect(Number(sv.expectationValue(new K.Pauli("ZZ")).re)).toBeCloseTo(1, 8);
    expect(Number(sv.expectationValue(new K.Pauli("Z"), [0]).re)).toBeCloseTo(0, 8);
    expect(Number(sv.expectationValue(K.SparsePauliOp.fromList([["ZI", 1]]), [0]).re))
      .toBeCloseTo(0, 8);
  });

  test("AmplitudeEstimation works without a Grover operator and validates input", () => {
    const a = new K.QuantumCircuit(1);
    a.ry(Math.PI / 2, 0); // amplitude 0.5 (exactly representable with 3 eval bits)
    const ae = new K.AmplitudeEstimation({ num_eval_qubits: 3 });
    const res = ae.estimate(a);
    expect(res.estimation).toBeCloseTo(0.5, 2);
    // non-circuit groverOperator is rejected with a clear error
    expect(() => ae.estimate(a, [0])).toThrow(TypeError);
  });

  test("optimizers accept both camelCase and snake_case options", () => {
    const adam = new K.Adam({ maxIter: 50, learningRate: 0.5 });
    expect(adam.maxIter).toBe(50);
    expect(adam.learningRate).toBe(0.5);
    const adam2 = new K.Adam({ maxiter: 50, learning_rate: 0.5 });
    expect(adam2.maxIter).toBe(50);
    expect(adam2.learningRate).toBe(0.5);
    const cobyla = new K.COBYLA({ maxIter: 40, tolerance: 1e-3 });
    expect(cobyla.maxiter).toBe(40);
    const cobyla2 = new K.COBYLA({ maxiter: 40, tol: 1e-3 });
    expect(cobyla2.maxiter).toBe(40);
    const gd = new K.GradientDescent({ learning_rate: 0.2, maxiter: 30 });
    expect(gd.maxIter).toBe(30);
    expect(gd.learningRate).toBe(0.2);
  });

  test("graphState accepts an edge list with inferred qubit count", () => {
    const qc = K.graphState([[0, 1]]);
    expect(qc.numQubits).toBe(2);
    const qc2 = K.graphState(3, [[0, 2]]);
    expect(qc2.numQubits).toBe(3);
  });

  test("QASM3Parser.parse accepts the source as an argument", () => {
    const qc = new K.QuantumCircuit(1, 1);
    qc.h(0); qc.measure(0, 0);
    const qasm = new K.QASM3Exporter().export(qc);
    const parsed = new K.QASM3Parser().parse(qasm);
    expect(parsed.numQubits).toBe(1);
  });

  test("weightedAdder computes weighted sums correctly", () => {
    for (const weights of [[1, 1], [2, 1], [3, 1], [1, 2, 3]]) {
      const nState = weights.length;
      const adder = K.weightedAdder(nState, weights);
      for (let x = 0; x < (1 << nState); x++) {
        const q = new K.QuantumCircuit(adder.numQubits);
        for (let i = 0; i < nState; i++) if ((x >> i) & 1) q.x(i);
        q.compose(adder, [...Array(adder.numQubits).keys()], null, false, true);
        const sv = K.Statevector.fromCircuit(q);
        let observed = -1, maxAmp = 0;
        for (let i = 0; i < (1 << adder.numQubits); i++) {
          const mag = Math.abs(sv.data.data[i].re) + Math.abs(sv.data.data[i].im);
          if (mag > maxAmp) { maxAmp = mag; observed = i; }
        }
        const expectSum = weights.reduce((acc, w, i) => acc + w * ((x >> i) & 1), 0);
        expect(observed >> nState).toBe(expectSum);
        expect(observed & ((1 << nState) - 1)).toBe(x);
        expect(maxAmp).toBeGreaterThan(0.99);
      }
    }
  });

  test("draperQFTAdder adds in place", () => {
    const n = 2;
    const adder = K.draperQFTAdder(n);
    for (let a = 0; a < 4; a++) for (let b = 0; b < 4; b++) {
      const q = new K.QuantumCircuit(2 * n);
      for (let i = 0; i < n; i++) if ((a >> i) & 1) q.x(i);
      for (let i = 0; i < n; i++) if ((b >> i) & 1) q.x(n + i);
      q.compose(adder, [...Array(2 * n).keys()], null, false, true);
      const sv = K.Statevector.fromCircuit(q);
      let observed = -1, maxAmp = 0;
      for (let i = 0; i < (1 << (2 * n)); i++) {
        const mag = Math.abs(sv.data.data[i].re) + Math.abs(sv.data.data[i].im);
        if (mag > maxAmp) { maxAmp = mag; observed = i; }
      }
      expect(observed & 3).toBe(a);
      expect(observed >> n).toBe((a + b) % 4);
      expect(maxAmp).toBeGreaterThan(0.99);
    }
  });

  test("cdkmRippleCarryAdder adds with carry restored", () => {
    const n = 2;
    const adder = K.cdkmRippleCarryAdder(n);
    for (let a = 0; a < 4; a++) for (let b = 0; b < 4; b++) {
      const q = new K.QuantumCircuit(adder.numQubits);
      for (let i = 0; i < n; i++) if ((a >> i) & 1) q.x(i);
      for (let i = 0; i < n; i++) if ((b >> i) & 1) q.x(n + i);
      q.compose(adder, [...Array(adder.numQubits).keys()], null, false, true);
      const sv = K.Statevector.fromCircuit(q);
      let observed = -1, maxAmp = 0;
      for (let i = 0; i < (1 << adder.numQubits); i++) {
        const mag = Math.abs(sv.data.data[i].re) + Math.abs(sv.data.data[i].im);
        if (mag > maxAmp) { maxAmp = mag; observed = i; }
      }
      expect(observed & 3).toBe(a);
      expect((observed >> n) & 3).toBe((a + b) % 4);
      expect((observed >> (2 * n)) & 1).toBe(0); // ancilla restored
      expect(maxAmp).toBeGreaterThan(0.99);
    }
  });

  test("hrsCumulativeMultiplier multiplies (mod 2^(n+1))", () => {
    const n = 2;
    const mult = K.hrsCumulativeMultiplier(n);
    for (let a = 0; a < 4; a++) for (let b = 0; b < 4; b++) {
      const q = new K.QuantumCircuit(mult.numQubits);
      for (let i = 0; i < n; i++) if ((a >> i) & 1) q.x(i);
      for (let i = 0; i < n; i++) if ((b >> i) & 1) q.x(n + i);
      q.compose(mult, [...Array(mult.numQubits).keys()], null, false, true);
      const sv = K.Statevector.fromCircuit(q);
      let observed = -1, maxAmp = 0;
      for (let i = 0; i < (1 << mult.numQubits); i++) {
        const mag = Math.abs(sv.data.data[i].re) + Math.abs(sv.data.data[i].im);
        if (mag > maxAmp) { maxAmp = mag; observed = i; }
      }
      expect(observed & 3).toBe(a);
      expect((observed >> n) & 3).toBe(b);
      expect((observed >> (2 * n)) & 7).toBe((a * b) % 8);
      expect(maxAmp).toBeGreaterThan(0.99);
    }
  });

  test("DiagonalGate follows the qiskit amplitude convention", () => {
    const qc = new K.QuantumCircuit(1);
    qc.diagonal([1, -1], 0);
    const op = K.Operator.fromCircuit(qc);
    expect(op.data.get(0, 0).re).toBeCloseTo(1, 10);
    expect(op.data.get(1, 1).re).toBeCloseTo(-1, 10);
  });

  test("mid-circuit measurement collapses the state", () => {
    const qc = new K.QuantumCircuit(1, 2);
    qc.measure(0, 0);
    qc.x(0);
    qc.measure(0, 1);
    const counts = K.simulate(qc, 64).getCounts().toDict();
    // c0 measured before the X (0), c1 after the X (1): key = c1 c0 = "10"
    expect(Object.keys(counts)).toEqual(["10"]);
  });

  test("NumPyMinimumEigensolver returns the true ground state", () => {
    const h = K.SparsePauliOp.fromList([["Z", 1.0], ["X", 0.5]]);
    const res = new K.NumPyMinimumEigensolver().computeMinimumEigenvalue(h);
    expect(Number(res.eigenvalue)).toBeCloseTo(-Math.sqrt(1.25), 8);
  });

  test("PhaseEstimation recovers the eigenphase of T on |1>", () => {
    const u = new K.QuantumCircuit(1);
    u.t(0);
    const prep = new K.QuantumCircuit(1);
    prep.x(0);
    const res = new K.PhaseEstimation({ numEvaluationQubits: 3 }).estimate(u, prep);
    expect(res.phase).toBeCloseTo(0.125, 2);
  });
});
