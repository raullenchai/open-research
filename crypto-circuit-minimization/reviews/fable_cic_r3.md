**第三轮终审结论：`crypto_circuit_minimization` v7.2（`a4634bc`）**

本轮只读，没有编译，也没有运行 Kissat、drat-trim、任一验证器或 mockturtle。

- **ePrint/arXiv：9.5/10，GO**（R2 为 9.3）。
- **IACR CiC：8.4/10，ACCEPT**（R2 为 7.8 Minor Revision）。前提是投稿前换成匿名 `iacrcc` 稿；技术上已无阻塞项。

**R2 P0-1（纯 SAT 深层负对照）：CLOSED**
- `sha256_deep_sat.json` 是中段门 `t57328`（源行 57,336）的 XOR↔XNOR 变异：282 变量、894 子句、`status=SAT`、`pure_sat=true`、`bdd_lemmas_injected=0`。
- Kissat 模型只取 116 个锥前沿值，由独立解释器在变异锥上重放（`formal_equiv_cec.py:703–763`）。
- 全电路向量仍是硬编码的确定性向量，但 JSON 和正文第 4 节都明说它不是从锥模型推出的；摘要也已改成 "not a SAT-extracted model"，不再过度表述。
- T1 / T1−1 / T1+IV4 锥依赖双 ROBDD 实现而非纯 CDCL，这一点已写进 `main.tex:202`。
- 残留：对照的 CNF（`out/sha256_deep_sat.cnf.gz`）没有打包，只有摘要；只在 Fixed-IV、单机上跑过；摘要没有提到这个新对照。

**R2 P0-2（主机名泄露）：CLOSED**
- 已跟踪文件和全部 gzip 解压内容中，`attlocal` / `[private build hostname]` / `[private filesystem path]` 均零命中，唯一匹配是扫描器自身的拆分字面量。
- `column_cell_lower_bounds.json` 和两份 `sha256.log` 的 Kissat 横幅都已改为 `<build-host>`。
- `check_privacy.py:20` 新增了 `build_hostname` 规则；`privacy_scan.json` 报 228 个文件、39 个 gzip 流、`hits: []`，与我的独立 grep 一致。

**第 3 项（mockturtle 导出、C++17 认证、DRAT 重放）：基本成立，有两处不完整**
- 物理门计数与日志、正文逐项吻合：导出后 NIST 对 v4 为 111,782 / 111,025（Fixed-IV）和 114,392 / 114,177（Variable-IV）。正文如实写了 v4 自身只省 183/199 个物理门。
- C++17 只认证了 Variable-IV 的收敛导出（19,104 条义务、0 拒绝、256/256 输出），其余三个仍只有 4,096 向量；正文已如实限定。
- 这份认证 JSON 没有输入文件的 SHA-256，导出网表也没有打包，所以它与 benchmark 里的 `export_slp_sha256` 之间没有机器可查的绑定。
- `--verify-drat-bundle`：9/9 `VERIFIED`，18/18 个 CNF/DRAT 摘要与包内文件一致，检查器哈希 `070ae300…` 与当前源码一致。它只覆盖列单元证明；666 个混合批次的 DRAT 仍未打包，正文已承认。

**投稿前必须处理**
- `main.tex` 仍是署名的 `article` 类。上传 CiC 前请换成 `iacrcc` 并按 CFP 核实双盲要求。
- 作者身份还出现在 `README.md`、`paper/BUILD.txt`、`reviews/` 里；匿名补充材料包需要一并清理。目录名 `studio_ultra` / `mzr2` 建议中性化。

**建议但不阻塞**
- 打包四份收敛导出网表和深层 SAT 的 CNF，并在 C++ 认证 JSON 里写入输入哈希。
- 把 Fixed-IV 的收敛导出也用 C++ 认证一次。
- R2 的 P1-2 到 P1-4（两机证据不能自证机器身份、对照流程不是 DAC 2019 的 MC 流程、C++ 独立性只在实现层）本轮没有变化。

manifest 219/219 哈希吻合。`reviews/fable_cic_r3.md` 仍是 0 字节，我按只读约束没有写入；`.claude/todo.md` 不存在。
