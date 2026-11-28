# Paper 2 verification scope in this archive

The supplied public companion snapshot contained scripts and a PDF, but no
Lean tree or proof-chain board. This note records the v2 verification scope;
it is not a replacement proof of the paper's theorems.

- Layer 1: the paper states unconditional sparse-class results at rate 1/4,
  with its stated nondegeneracy and domain hypotheses: K <= 10, K_4 <= 12,
  and K_3 <= 9. The universal scale lift remains a paper proof, not a result
  established by the finite checks here.
- `scripts/layer1_algebraic_cert.py`: independent exhaustive modular-arithmetic
  verification of eight prime/base-case panels, 48 pencils and 1,296 challenges.
  Checks equality of agreement scores along action orbits, detects fixed-half
  boundary degeneracies, and verifies at most eight nonzero bad challenges and
  an exact finite-field eliminator of degree at most eight for nondegenerate
  pencils. This is not a universal-characteristic Gröbner-basis certificate.
- The `(4,5)` pencil at `(8,2)` is a degenerate boundary family, explicitly
  detected over both admissible primes 17 and 41. It is not subject to <= 8.
- Layers 2–3: remain conditional on the named conjectures; the 80.4 KiB and
  approximately 2x general-input deployment comparison is conditional on
  closing those layers and the scoped multi-round extension.

No Lean build, heavy enumeration, or symbolic elimination was run. Historical
script paths in the paper's appendix are provenance references, not a claim
that every historical script is bundled in this public companion snapshot.
