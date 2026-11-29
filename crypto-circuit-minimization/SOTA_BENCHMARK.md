# Benchmark ledger — historical comparison context

This ledger is adapted from the project's 26 November 2026 working ledger.
It is not a current, exhaustive literature survey. The original ledger mixed
search targets, earlier intermediate results, and priority claims. Those claims
are qualified here; the final packaged results and proof scopes are authoritative
in [RESULTS_SUMMARY.md](RESULTS_SUMMARY.md).

| Function / category | Comparison reference | Packaged result / interpretation |
|---|---|---|
| AES inverse A35/AD3 | NIST 149 G / D26 | 142 G / D29; 145 G / D26; faster archive points remain |
| AES selector A41/AD6 | NIST 151 G / D24 | 149 G / D28; gate saving with depth tradeoff |
| SM4 | Working ledger cites Wei et al., 108 G | 111 G / D25, three gates higher; external implementation not reverified |
| SM4 low AND / low AD | No complete literature audit supplied | 28 AND at AD5 or AD4; 35 AND at AD3; no priority or minimum claim |
| Anubis + Clefia M0 | NIST archive 98 XOR / D9 | 96 XOR / D9 or 98 XOR / D8 |
| Grøstl | NIST archive 410 XOR / D12 | 409 XOR / D12 or 410 XOR / D11 |
| Khazad | NIST archive 366 XOR / D18 | 363 XOR / D16 |
| Whirlwind M0 | NIST archive 183 XOR / D14 | 182 XOR / D14 |
| Whirlpool + Maelstrom | NIST archive 425 XOR / D11 | 425 XOR / D9 |
| Twofish | NIST archive 111 XOR / D8 | 111 XOR / D7 |
| Camellia / ARIA S2 / ARIA S4 | Embedded RFC truth tables | 107 / 108 / 107 gates; verified constructions, no global record claim |

The source ledger also listed AES search targets of 27 AND, fewer than 103 total
gates, and fewer than 35 AND at AD3. These are unresolved search targets, not
results established by this package. Its contemporary MixColumns figures were
not independently surveyed here. Later linear-circuit papers must be reviewed
before making claims beyond the specific archive comparisons.

The SM4 literature attribution is Wei et al., IJICS 20(1/2), 1–26 (2023),
DOI `10.1504/IJICS.2023.127999`; the earlier ePrint `2019/738` is marked withdrawn
in the source audit. Neither external implementation is included or certified.
