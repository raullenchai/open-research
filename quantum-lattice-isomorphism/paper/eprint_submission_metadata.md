# IACR Cryptology ePrint Archive — Submission Metadata

Submission URL: <https://eprint.iacr.org/submit>

## 1. Title

```text
Quantum Cryptanalysis of Lattice Isomorphism
```

## 2. Authors

- **Author 1**:
  - Name: `Raullen Chai`
  - ORCID ID: `0009-0000-6665-8698`
  - Email: `raullen@machinefi.com`
  - Institution: `MachineFi Labs`
- **Author 2**:
  - Name: `Xinxin Fan`
  - ORCID ID: `0000-0002-4592-6603`
  - Email: `xinxin@machinefi.com`
  - Institution: `MachineFi Labs`

## 3. Abstract (UTF-8 + MathJax-Safe)

```text
Post-quantum lattice cryptography has two distinct worlds. Standards such as ML-KEM, ML-DSA, and FN-DSA protect secrets through noisy linear equations, short-relation problems, or large-modulus trapdoors. A growing family of signatures, blind signatures, identity-based encryption (IBE), and fully homomorphic encryption (FHE) instead relies on the Lattice Isomorphism Problem (LIP): recovering a secret change of basis that maps a scrambled public lattice back to a known reference grid. The standard quantum-sieving baseline costs $2^{0.265m+16.4}$ gates and $2^{0.2075m}$ bits of quantum random-access memory (QRAM) in dimension $m$. Anthropic's November 2026 lattice-class-state framework achieves quasi-polynomial quantum time, yet literal instantiations still exceed $2^{48540}$ gates for depth-$64$ leveled FHE at $m=16384$. Does that asymptotic advance pose any concrete threat at cryptographic dimensions?

We present the first concrete quantum cryptanalysis across the entire LIP family, turning a previously "galactic" asymptotic framework into concrete sub-sieve attacks. By decoupling basis preconditioning from coherent quantum recovery—reshaping the public basis first, transporting its geometry cleanly to the dual without multiplicative rounding losses, and sizing quantum registers to each layer's precision to halve logical qubit buffers asymptotically—we eliminate the unpreconditioned overhead. In standard oracle and reversible-circuit models, this cuts worst-case modeled gate costs by roughly $2^{36}$ at $m=1024$ and by roughly $2^{3253}$ at $m=16384$, bringing depth-$64$ leveled FHE from $2^{48540}$ down to $2^{1106}$ gates versus $2^{4358}$ for quantum sieving. Even with zero QRAM, classical-sieve preconditioning overtakes unlimited-QRAM quantum sieving at dimension $869$, and polynomial-space pruned enumeration crosses at $1743$.

Across all five major LIP families, our results draw a clean security boundary: small blind signatures and current HAWK parameters survive, whereas high-dimensional LIP IBE/FHE, Barnes–Wall lattices, and safe-prime Module-LIP suffer steep modeled security losses. Every claim is backed by exact algebraic proofs, reduced-dimension quantum statevector simulations, and outward-rounded interval arithmetic. Equally important, these speedups rely fundamentally on LIP's known reference-lattice promise and cause zero demonstrated practical security loss across fifteen standardized or deployed LWE, SIS, NTRU, and IND-CPA FHE schemes—confirming that post-quantum migration to ML-KEM, ML-DSA, FN-DSA, and SLH-DSA should proceed without delay.
```

## 4. Category and Keywords

- **Category**: `Attacks and cryptanalysis` (or `Public-key cryptography`)
- **Keywords**:
  ```text
  lattice isomorphism, quantum cryptanalysis, discriminant exponent, BKZ, lattice class states, zero QRAM, module lattices, homomorphic encryption, directed intervals
  ```

## 5. Publication Information

- `Published nowhere else. Please update in the future if it is published elsewhere.`

## 6. Additional Notes (Public)

```text
Public verification artifact repository (reproducible fplll BKZ-60 benchmarks up to m=512, 39-qubit GPU and multi-seed blind quantum statevector simulations, exact algebraic checks, 44-digit outward-rounded interval certificates, and one-command offline verifier): https://github.com/raullenchai/open-research/tree/main/quantum-lattice-isomorphism
```

## 7. License

- `Creative Commons Attribution 4.0 International (CC BY 4.0)`
