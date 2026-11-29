**Round-3 终审：`crypto_circuit_minimization` v4（`5a7a7b3`，与 `origin/main` 同步）**

## 1. 评分与结论

| 目标 | 分数 | 结论 |
|---|---|---|
| ePrint / arXiv | **8.5 / 10** | **CONDITIONAL-GO**：只剩一个条件，改 B1 那一句话（约 5 分钟）即可今天上传；B2 建议顺手做 |
| TCHES / CiC | **5.5 / 10** | **NO-GO**：ABC 的 AIG 流程没有回答 XAG 乘法复杂度问题，增量仍是 43/47 个 AND |

没有发现数字错误；R2 的 A1–A8 除两个小尾巴外全部解决。

## 2. R2 清单逐项审计

- **DRAT 独立重放（21,899 与 22,270）：已解决。**
  - `src/formal_equiv_cec.py` 的实际哈希是 `64e1acf8…dd953`，与两份证书、`evidence.json`、`proof_provenance.json` 一致。
  - 两份证书的 137/137 和 139/139 批次全部是 UNSAT、`cnf_audit` 为真、`drat_checked` 为真；义务数 17,429 和 17,792，割点拒绝数为 0。
  - 11 份证书的文件哈希和解压后的电路哈希全部与 `evidence.json` 匹配；`manifest.json` 的 147 个条目全部匹配。
- **四个负对照：已解决。** 四份报告都已打包，文件哈希相符。我自己在 21,899 电路上翻转了第 56,170 行（`XOR t56162 t56097 t56161`），随机向量下 256 个输出位全部出现差异，深层对照是真的。
- **`proof_trust` 的 ROBDD 归属：已解决。** 两份重放证书和三份归档 Fixed-IV 证书都写明了 ROBDD Shannon 归约。
- **表 3 的 `111,357 G` 行：已解决。** (21,961, 1,604, 111,357, 5,024) 与证据一致，`ripple-flat` 有一句定义，措辞已改为 "smallest certified"。
- **表 5 的 `poly19 111/560/13`：已解决。** 该行在生成的表里，`evidence.json` 有对应记录（n=19，742 个向量）。
- **表 6（ABC 1.01）：已解决。** 四行与 `abc_benchmark.json` 逐项一致，该文件哈希与证据相符；3.44/3.51 倍、4,899/4,758 个节点、384/380 层的算术都正确。
- **引用与文字：基本解决。** 28 个引用键全部有定义，PDF 无 `??`；`cenk2009` 已换 DOI，Bristol 已补全 7 位作者，mockturtle 和 DATE 2020 已引用；摘要 164 词；引号、"and and"、"v2"、"not published"、日期、`y133` 说明、表 1 标注都已修好。
- `verify_all_records.py` 通过（76 条记录，0 失败）；`check_sources.py` 报 0 个未定义引用。

## 3. 仍存在的问题

- **B1（上传前必须改）：`poly19` 的 157/495/10 点披露不完整。**
  - 正文只说它 "深度更大，无法支配基线"。但它一旦属实，会直接支配你表 5 里自己的 199/497/10（AND 和总门数更少，两个深度相同）。
  - 表 5 的 "non-dominated" 严格说没错，因为该点被排除在已审计语料之外，但审稿人会认为这是选择性陈述。加一句 "若经验证，它将支配我们的 199/497/10 点" 即可。
- **B2（建议改）：`drat-trim` 没有引用。** 它出现在摘要和 §3，`refs.bib` 里没有条目；应补 Wetzler–Heule–Hunt（SAT 2014）。`yosys` 同样未引用。
- **B3（小）：论文没有固定 commit。** R2 的 A5 要求 "仓库 URL 加 commit"，现在只有 URL；建议打一个 tag 写进正文。
- **B4（小）：深层对照的报告太薄。** 它只有状态和 `full_circuit_counterexample_verified: true`，没有见证输入，也没有被变异电路的哈希，读者无法仅凭文件复核。
- **B5（小）：DRAT 证明文件本身没有打包。** 证书里的 `reports/drat-final/…` 路径在包里不存在，只有每批次的哈希；正文已披露这一点。
- **B6（排版）：** ABC 小节放在 §4 "Supporting circuits" 里，但内容是 SHA，且标题大小写与其他小节不一致；表 3 后面有两个只有一句话的孤立段落。
- **B7（溯源命名）：** `proof_provenance.json` 里 `upstream_current_checker_sha256` 的值等于归档的 fixed6 检查器哈希，字段名容易误导。

**TCHES 仍缺的东西：** XAG 原生的乘法复杂度对照（mockturtle）、ROBDD 引理的独立重放、其余 9 份证书的 DRAT 重放、`y133` 的根因。

**我没有做的事：** 没有重跑 SAT/BDD/DRAT 重放和 ABC，没有联网核对参考文献，没有重新生成 `metrics.tex`（只比对了生成的表行）。`verify_all_records.py` 会改写 `reports/master_verification.json`，我已还原。`reviews/fable_paper_r3.md` 是一个 0 字节的未跟踪文件，我没有写入。
