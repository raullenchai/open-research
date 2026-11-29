# Fukuoka MQ Challenge Type III — submission record

Raullen Chai (MachineFi Labs)
Email: raullenchai@gmail.com


- Participant: Raullen Chai
- Institute: MachineFi Labs
- Email: raullenchai@gmail.com
- Type: III; n=39; m=78; seed=0; field GF(31)
- Instance: `challenge-3-39-0`
- Submitted: 2026-11-28 PST / 2026-11-29 JST

## Answer

```text
[29, 16, 14, 28, 3, 25, 21, 3, 25, 28, 2, 11, 15, 16, 23, 12, 19, 26, 12, 24, 11, 26, 20, 13, 22, 2, 20, 18, 21, 8, 3, 14, 3, 6, 14, 2, 27, 0, 18]
```

## Method and runtime

Hybrid k=1 matrix-free XL at D=7 with F5 syzygy pruning, four-target gather folding, INT8 Tensor Core asymmetric Block Wiedemann (b=192, m_L=384), and out-of-core two-dimensional tiled GPU Half-GCD / PM-Basis.

Eight of 31 guesses were evaluated across a heterogeneous GPU cluster in approximately 96 hours (4.0 days), 2026-11-24–2026-11-28. Winning x_38=18 ran on one NVIDIA L40S: BW1 approximately 16.95 hours, BW2 6.71 hours (24,169.18 seconds), BW3 124.11 seconds. Generator #0, delta=236352; all 78 original equations independently verified zero modulo 31.

Submission portal: https://www.mqchallenge.org/.
