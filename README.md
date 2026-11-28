# Open Research

Open research papers, reproducible artifacts, formal verification suites, and cryptographic/systems implementations by **Raullen Chai** and collaborators at **MachineFi Labs**.

Each subdirectory is a self-contained publication package containing the manuscript PDF, LaTeX source, reproducible code, verified artifacts, and license notices.

## Publications & Artifacts

| Year | Project | Preprint / Venue | Artifact & Links | Summary |
| :--- | :--- | :--- | :--- | :--- |
| **2026** | **[Packing Stern into L2: GPU-Accelerated Primal-Shortened ISD for High-Codimension Binary Goppa Key Recovery](tii-mceliece-gpu/)** | [IACR ePrint 2026/2993](https://eprint.iacr.org/2026/2993) | [PDF](tii-mceliece-gpu/paper/main.pdf) · [Directory](tii-mceliece-gpu/) · [Visual Explainer](https://raullenchai.github.io/tii-mceliece-gpu/explainer.html) · [Standalone Repo](https://github.com/raullenchai/tii-mceliece-gpu) | Cooperative L2-sized GPU Stern-style ISD (`v4`/`v5`), solving **5/5** TII McEliece Track-2 key-recovery challenges up to $mt=153$ (`TII-245`, `TII-228`, `TII-237`, `TII-235`, `TII-185`) with 174,796 verified codewords and zero-dependency witness verification. |

## Repository Conventions

- **Self-contained artifacts**: Every project directory carries its own `README.md`, `paper/`, `src/`, verification scripts, and `LICENSE` / `NOTICE` files where applicable.
- **Permanent standalone mirrors**: Where a published paper cites an earlier standalone repository URL (e.g., [`raullenchai/tii-mceliece-gpu`](https://github.com/raullenchai/tii-mceliece-gpu)), that standalone repository is preserved intact so published links never break.

## License

Unless otherwise noted inside a specific project subdirectory, code in this repository is released under the [Apache License 2.0](LICENSE). Please check each project's `LICENSE` and `NOTICE` files for third-party attributions.
