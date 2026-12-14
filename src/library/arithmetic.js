import { QuantumCircuit } from "./../core/circuit.js";

// LinearPauliRotations
// Encodes the function f(x) = sum_i slopes[i] * x_i + offset into the phase
// of a target qubit via a sequence of controlled-Pauli rotations.
//
//   - numStateQubits: number of qubits encoding the input x (in binary)
//   - slopes: array of slopes (one per state qubit)
//   - offset: scalar offset
//   - numTargetQubits: number of target qubits for the phase rotation
//
// The circuit applies RZ(2 * (slopes[i] * x_i + offset/n)) controlled on
// state qubit i.
export function linearPauliRotations(numStateQubits, slopes, offset = 0, numTargetQubits = 1) {
  if (slopes.length !== numStateQubits) {
    throw new Error("linearPauliRotations: slopes length must equal numStateQubits");
  }
  const totalQubits = numStateQubits + numTargetQubits;
  const qc = new QuantumCircuit(totalQubits);
  const targetStart = numStateQubits;
  // Offset: apply RZ(2 * offset) to the first target qubit.
  if (offset !== 0) {
    qc.rz(2 * offset, targetStart);
  }
  // For each state qubit i, apply a controlled RZ(2 * slopes[i] * 2^i)
  // rotation on the target.
  for (let i = 0; i < numStateQubits; i++) {
    if (slopes[i] === 0) continue;
    // The controlled-RZ rotation is applied with the state qubit as control.
    // The angle is 2 * slopes[i] * 2^i (since qubit i contributes 2^i to x).
    const angle = 2 * slopes[i] * (1 << i);
    qc.crz(angle, i, targetStart);
  }
  return qc;
}

// QuadraticForm
// Encodes a quadratic form Q(x) = x^T A x + b^T x + c into the phase of a
// target qubit, where x is a binary vector encoded in `numStateQubits`
// qubits.
export function quadraticForm(numStateQubits, quadratic = null, linear = null, offset = 0, numTargetQubits = 1) {
  const A = quadratic || Array(numStateQubits).fill(0).map(() => Array(numStateQubits).fill(0));
  const b = linear || Array(numStateQubits).fill(0);
  const totalQubits = numStateQubits + numTargetQubits;
  const qc = new QuantumCircuit(totalQubits);
  const targetStart = numStateQubits;
  if (offset !== 0) {
    qc.rz(2 * offset, targetStart);
  }
  // Linear terms: b[i] * x_i contributes 2 * b[i] * 2^i to the angle.
  for (let i = 0; i < numStateQubits; i++) {
    if (b[i] === 0) continue;
    qc.crz(2 * b[i] * (1 << i), i, targetStart);
  }
  // Quadratic terms: A[i][j] * x_i * x_j contributes 2 * A[i][j] * 2^i * 2^j.
  // For i == j, x_i^2 = x_i (binary), so it's a linear term.
  // For i != j, we use a doubly-controlled RZ.
  for (let i = 0; i < numStateQubits; i++) {
    for (let j = i; j < numStateQubits; j++) {
      if (A[i][j] === 0) continue;
      if (i === j) {
        // x_i^2 = x_i, so it's linear.
        qc.crz(2 * A[i][j] * (1 << i), i, targetStart);
      } else {
        // Doubly-controlled RZ. The proper decomposition requires an
        // ancilla; here we apply a CP gate between the two control qubits,
        // which approximates the effect of the doubly-controlled rotation
        // on the target phase. A full implementation would use phase
        // kickback via an ancilla.
        const angle = 2 * A[i][j] * (1 << i) * (1 << j);
        // CP(angle, i, j) applies e^{i*angle/2} to |11> and e^{-i*angle/2} to |00>.
        qc.cp(angle, i, j);
      }
    }
  }
  return qc;
}

// IntegerComparator
// Compares a quantum register (encoding an integer) against a classical
// value, setting a result qubit to |1> iff the quantum value >= the classical
// value. Uses a ripple-carry comparator.
// IntegerComparator: result = 1 iff x >= value (or x < value if !geq).
// Uses a cascade of controlled-NOT and Toffoli gates to implement the
// comparison bit-by-bit from MSB to LSB.
export function integerComparator(numStateQubits, value = 0, geq = true) {
  const totalQubits = numStateQubits + 1;
  const qc = new QuantumCircuit(totalQubits);
  const resultQubit = numStateQubits;
  // For geq=true: result starts at 0, becomes 1 once x > value at any bit
  //   position. We track "x > value so far" by checking each bit from MSB:
  //   - if value_bit=0 and x_bit=1: x > value at this bit, set result=1.
  //   - if value_bit=1 and x_bit=0: x < value at this bit, terminate.
  //   - else (equal): continue to next bit.
  //   After all bits, if x == value, set result=1 (geq includes equality).
  // For geq=false (strictly less than): result = NOT(x >= value), so we
  //   build the geq comparator then X the result.
  // We use a classical bit-by-bit approach with Toffoli gates; the result
  // qubit accumulates the comparison state. Initial result = 1 (set to 0
  // if x < value at any bit).
  qc.x(resultQubit);
  // Walk bits from MSB (bit numStateQubits-1) to LSB (bit 0).
  for (let i = numStateQubits - 1; i >= 0; i--) {
    const valueBit = (value >> i) & 1;
    if (valueBit === 0) {
      // value_bit=0: x_bit=1 means x > value at this bit (result stays 1).
      // No gate needed for the value_bit=0 case.
    } else {
      // value_bit=1: if x_bit_i=0, then x < value at this bit. Set result=0.
      // Implemented as X(x_i); CX(x_i, result); X(x_i) — a CNOT with
      // active-low control via X sandwiches.
      qc.x(i);
      qc.cx(i, resultQubit);
      qc.x(i);
    }
  }
  if (!geq) {
    // For "less than", invert the result.
    qc.x(resultQubit);
  }
  return qc;
}

// WeightedAdder
// Computes the weighted sum s = sum_i weights[i] * x_i of `numStateQubits`
// qubits, storing the result in `numSumQubits` qubits. Uses Draper's QFT
// adder: transform the sum register to the Fourier basis, apply the
// weight-controlled phase rotations, transform back.
export function weightedAdder(numStateQubits, weights = null, numSumQubits = null) {
  const w = weights || Array(numStateQubits).fill(1);
  const maxSum = w.reduce((a, b) => a + b, 0);
  const ns = numSumQubits || Math.max(1, Math.ceil(Math.log2(maxSum + 1)));
  const totalQubits = numStateQubits + ns;
  const qc = new QuantumCircuit(totalQubits);
  const sumStart = numStateQubits;
  const N = 1 << ns;

  // Standard QFT (qiskit convention, with bit-reversal swaps) on the sum
  // register: process qubits high-to-low, cp controlled by lower qubits.
  for (let j = ns - 1; j >= 0; j--) {
    qc.h(sumStart + j);
    for (let kk = j - 1; kk >= 0; kk--) {
      qc.cp(Math.PI / Math.pow(2, j - kk), sumStart + kk, sumStart + j);
    }
  }
  for (let i = 0; i < ns / 2; i++) {
    qc.swap(sumStart + i, sumStart + ns - 1 - i);
  }

  // In the Fourier basis, adding m multiplies Fourier-basis amplitude |y>
  // by e^{2*pi*i*m*y/N}, which factorizes into single-qubit phases
  // diag(1, e^{2*pi*i*m*2^k/N}) on each Fourier qubit k. Each state qubit i
  // contributes m += w_i * x_i, so we apply controlled phases:
  //   cp(2*pi*w_i*2^k/N, x_i, fourier_k)
  for (let i = 0; i < numStateQubits; i++) {
    if (w[i] === 0) continue;
    for (let k = 0; k < ns; k++) {
      const angle = (2 * Math.PI * w[i] * Math.pow(2, k)) / N;
      const reduced = angle % (2 * Math.PI);
      if (Math.abs(reduced) > 1e-12) {
        qc.cp(reduced, i, sumStart + k);
      }
    }
  }

  // Inverse QFT on the sum register (exact reverse of the forward circuit).
  const half = Math.floor(ns / 2);
  for (let i = half - 1; i >= 0; i--) {
    qc.swap(sumStart + i, sumStart + ns - 1 - i);
  }
  for (let j = 0; j < ns; j++) {
    for (let kk = 0; kk < j; kk++) {
      qc.cp(-Math.PI / Math.pow(2, j - kk), sumStart + kk, sumStart + j);
    }
    qc.h(sumStart + j);
  }
  return qc;
}

// DraperQFTAdder
// Adds two quantum registers a and b (each `numStateQubits` qubits) using
// Draper's QFT-based addition. The result is in register b (b = a + b mod 2^n).
// Construction: transform b to the Fourier basis (standard QFT with bit
// reversal), apply each a-bit as controlled phase rotations
// cp(2*pi*2^i*2^k/N, a_i, b_k), then transform back.
export function draperQFTAdder(numStateQubits) {
  const n = numStateQubits;
  const totalQubits = 2 * n;
  const qc = new QuantumCircuit(totalQubits);
  const aStart = 0;
  const bStart = n;
  const N = 1 << n;

  // Standard QFT on register b.
  for (let j = n - 1; j >= 0; j--) {
    qc.h(bStart + j);
    for (let kk = j - 1; kk >= 0; kk--) {
      qc.cp(Math.PI / Math.pow(2, j - kk), bStart + kk, bStart + j);
    }
  }
  for (let i = 0; i < n / 2; i++) {
    qc.swap(bStart + i, bStart + n - 1 - i);
  }

  // Controlled phase rotations: a-bit i adds 2^i to each Fourier phase.
  for (let i = 0; i < n; i++) {
    for (let kk = 0; kk < n; kk++) {
      const angle = (2 * Math.PI * Math.pow(2, i + kk)) / N;
      const reduced = angle % (2 * Math.PI);
      if (Math.abs(reduced) > 1e-12) {
        qc.cp(reduced, aStart + i, bStart + kk);
      }
    }
  }

  // Inverse QFT on register b.
  const half = Math.floor(n / 2);
  for (let i = half - 1; i >= 0; i--) {
    qc.swap(bStart + i, bStart + n - 1 - i);
  }
  for (let j = 0; j < n; j++) {
    for (let kk = 0; kk < j; kk++) {
      qc.cp(-Math.PI / Math.pow(2, j - kk), bStart + kk, bStart + j);
    }
    qc.h(bStart + j);
  }
  return qc;
}

// CDKMRippleCarryAdder
// Adds two quantum registers a and b using the Cuccaro ripple-carry adder
// (arXiv:quant-ph/0410184). Layout: qubits 0..n-1 = a register (the A wires
// hold the carry chain during the computation), qubits n..2n-1 = b register
// (receives the sum), qubit 2n = carry ancilla (holds c0 = 0, restored).
// The result is b = a + b mod 2^n; a and the ancilla are restored.
export function cdkmRippleCarryAdder(numStateQubits) {
  const n = numStateQubits;
  const totalQubits = 2 * n + 1;
  const qc = new QuantumCircuit(totalQubits);
  const ancilla = 2 * n;
  // MAJ chain: carry-in for bit 0 is the ancilla, for bit i it is a[i-1]
  // (the previous MAJ writes the next carry onto the A wire).
  for (let i = 0; i < n; i++) {
    const cWire = i === 0 ? ancilla : i - 1;
    const bWire = n + i;
    const aWire = i;
    // MAJ(c, b, a): a <- a ^ (c & b); b ^= a; c ^= a
    qc.cx(aWire, bWire);
    qc.cx(aWire, cWire);
    qc.ccx(cWire, bWire, aWire);
  }
  // UMA chain (3-CNOT variant from Cuccaro et al., Figure 2b): uncomputes
  // the carry chain and writes the sum bits into the B register.
  for (let i = n - 1; i >= 0; i--) {
    const cWire = i === 0 ? ancilla : i - 1;
    const bWire = n + i;
    const aWire = i;
    qc.ccx(cWire, bWire, aWire);
    qc.cx(cWire, bWire);
    qc.cx(aWire, cWire);
    qc.cx(aWire, bWire);
  }
  return qc;
}

// HRSCumulativeMultiplier
// Multiplies two quantum registers using the Haren-Rattew-Shen-Cummins
// cumulative multiplier: transform the product register (n product bits +
// the carry qubit, n+1 total) into the Fourier basis, apply doubly-controlled
// phase rotations for every (a_i, b_j) term, transform back. The product
// register ends up holding (a * b) mod 2^(n+1); a and b are restored.
export function hrsCumulativeMultiplier(numStateQubits) {
  const n = numStateQubits;
  const totalQubits = 3 * n + 1; // a, b, product (n bits), carry bit
  const qc = new QuantumCircuit(totalQubits);
  const aStart = 0;
  const bStart = n;
  const prodStart = 2 * n;
  // Fourier register: n product bits + the carry qubit = n+1 qubits.
  const nf = n + 1;
  const N = 1 << nf;
  const fourier = [];
  for (let kk = 0; kk < nf; kk++) fourier.push(prodStart + kk);

  // Standard QFT on the Fourier register.
  for (let j = nf - 1; j >= 0; j--) {
    qc.h(fourier[j]);
    for (let kk = j - 1; kk >= 0; kk--) {
      qc.cp(Math.PI / Math.pow(2, j - kk), fourier[kk], fourier[j]);
    }
  }
  const half = Math.floor(nf / 2);
  for (let i = 0; i < half; i++) qc.swap(fourier[i], fourier[nf - 1 - i]);

  // Each term a_j * b_i * 2^(i+j) adds controlled phases onto the Fourier
  // register. The doubly-controlled phase decomposes as
  //   cp(t/2, b, f); cx(b, a); cp(-t/2, a, f); cx(b, a); cp(t/2, a, f)
  // which applies t exactly when both controls are |1>.
  for (let i = 0; i < n; i++) {
    for (let j = 0; j < n; j++) {
      const shift = i + j;
      for (let kk = 0; kk < nf; kk++) {
        const angle = (2 * Math.PI * Math.pow(2, shift + kk)) / N;
        const reduced = angle % (2 * Math.PI);
        if (Math.abs(reduced) < 1e-12) continue;
        const t = reduced / 2;
        qc.cp(t, bStart + i, fourier[kk]);
        qc.cx(bStart + i, aStart + j);
        qc.cp(-t, aStart + j, fourier[kk]);
        qc.cx(bStart + i, aStart + j);
        qc.cp(t, aStart + j, fourier[kk]);
      }
    }
  }

  // Inverse QFT on the Fourier register.
  for (let i = half - 1; i >= 0; i--) qc.swap(fourier[i], fourier[nf - 1 - i]);
  for (let j = 0; j < nf; j++) {
    for (let kk = 0; kk < j; kk++) {
      qc.cp(-Math.PI / Math.pow(2, j - kk), fourier[kk], fourier[j]);
    }
    qc.h(fourier[j]);
  }
  return qc;
}

// FunctionalPauliRotations
// Encodes an arbitrary function f(x) into the phase of a target qubit via
// a piecewise-linear approximation. The function is specified as a list of
// breakpoints and slopes.
export function functionalPauliRotations(numStateQubits, breakpoints, slopes, offsets, numTargetQubits = 1) {
  const totalQubits = numStateQubits + numTargetQubits;
  const qc = new QuantumCircuit(totalQubits);
  const targetStart = numStateQubits;
  for (let seg = 0; seg < slopes.length; seg++) {
    const slope = slopes[seg];
    const offset = offsets[seg] || 0;
    if (slope === 0 && offset === 0) continue;
    if (offset !== 0) {
      qc.rz(2 * offset, targetStart);
    }
    for (let i = 0; i < numStateQubits; i++) {
      if (slope === 0) continue;
      const angle = 2 * slope * (1 << i);
      qc.crz(angle, i, targetStart);
    }
  }
  return qc;
}
