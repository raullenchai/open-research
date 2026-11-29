**Round-2 复审（CiC PC 视角）：`crypto_circuit_minimization` v7，`203e2d9`**

## 1. 评分与结论
| 目标 | R1 → R2 | 投票 |
|---|---|---|
| ePrint / arXiv | 9.0 → **9.3** | **GO** |
| IACR CiC | 6.5 → **7.8** | **MINOR REVISION**（弱接收；未到无条件 ACCEPT） |

v7 没有剩余的正确性级阻塞项。六个 P0 中四个关闭、两个部分关闭；离无条件接收还差两项，都是一天内能修的。

## 2. Round-1 六个 P0 逐项核对
- **P0-1（DRAT 对 SHA 是空的）：CLOSED。**
  - `formal_equiv_cec.py:537` 现在只在非 pure 模式调用 `bdd_check`，`:584` 断言 pure 批次引理数为 0。
  - 证书中 pure 批次 659/666 个，`bdd_lemmas_injected` 全为 0，全部 `s VERIFIED`。16,407/16,423/16,976 与摘要的 85.21%–85.29%/85.84% 吻合。
  - C++ 验证器 871 行，自带解析器、参考电路和补边 ITE ROBDD，两机各 18,783/19,104 条义务、0 拒绝、256/256 输出。
  - 我用自己从头写的 FIPS 压缩函数核对了 4 份 C++ 反例和 2 份 Python 深层向量，期望输出全部吻合。
- **P0-2（`independent_replay` 是打包时改写的）：CLOSED。**
  - 字段已删，`check_sources.py:235` 断言其不存在，历史证书统一标 single-run。
  - 两机证书是两份不同文件：Fixed-IV 批次数 837 对 830，公共批次 829/829 的 CNF 与 DRAT 摘要逐一相同，Variable-IV 841/841 相同。
  - 残留见 P1-2。
- **P0-3（下界"定理"四个问题）：CLOSED。**
  - 14 个实例全部入表；23 个 CNF/DRAT 文件哈希与报告一致；9 个 UNSAT 带 drat-trim 输出，5 个 SAT 带解码见证。
  - "arbitrary redundant encoding"已改为精确关系式 (1)。
  - 新推论用输入限制加两次全加器给出 7 输入自平铺列的 MC 恰为 3，我核对过上下界都成立。
  - 移位单元 MC ≥ 2 的次数论证正确（`c1⊕c2` 为 3 次）。
- **P0-4（消融不可复现）：CLOSED，但我没有重跑。**
  - `build_v4` 有五个开关，`--ablation` 驱动存在；全开行的哈希等于归档网表（`eeaeb9c6…`、`92179f53…`）。
  - 表 1 与 JSON 逐格一致；+3 AND 基线差、深度 +36、−582/−406 对账都已写进正文；docstring 已改为 −24。
- **P0-5（"更强对照"无证据）：PARTIALLY CLOSED。**
  - 驱动、mockturtle commit、日志和输入哈希都已打包，循环跑到指标不动点。
  - 但两轮即停，四个输入的 AND 一个没动；输出网表未导出、未认证，只有 4,096 向量。详见 P1-3。
- **P0-6（贡献量级偏小）：PARTIALLY CLOSED。**
  - 摘要已拆成"两个共享 + 三个 Fixed-IV 专用"机制，首分组范围和 CCS 2017 的接口限定都写明了。
  - 实质没变：Variable-IV 相对 v3 仍是 −24 AND，相对 CCS 2017 仍是 −26（0.12%），协议级成本数据仍为零。

## 3. 剩余阻塞项

**P0：无条件 ACCEPT 前必须修**
1. **纯 SAT 路径没有深层负对照，Python 的"见证"也不是检查器导出的。**
   - 唯一的 SAT 对照是 9 变量 22 子句的玩具实例。
   - 深层对照走的是 ROBDD 分支，只返回 `DETECTED_BDD_MISMATCH`；所附向量是 `:777` 硬编码的 `((i*17+3)>>(i%5))&1`，与检查器发现了什么无关。
   - 摘要"self-auditable deep-corruption witnesses for both verifiers"对 Python 一侧说过头了。
   - `:759–768` 的 `sha256_deep_sat` 分支已经写好，跑一次并打包即可。
2. **隐私扫描报 PASS，但包内泄露了主机名。**
   - `<build-host>` 出现在 3 个已跟踪文件里，共 16 处：`column_cell_lower_bounds.json` 14 处，两份 `negative-controls/sha256.log` 各 1 处（Kissat 构建横幅）。
   - `privacy_scan.json` 却写 `hits: []`，且自称覆盖内部主机名。
   - CiC 按我的记忆是双盲并要求 `iacrcc` 文档类；稿件现在是署名的 `article` 类。请对照 CFP 核实后一并处理。

**P1：明显加分**
1. **新机制所在的锥基本都不在 DRAT 覆盖内。**
   - BDD 辅助集合含 Fixed-IV 的 T1 字 1,488/1,536、T1−1 字 342/352、T1+IV4 字 32/32，Variable-IV 的 T1 与 T1−1 字全部（1,696/1,696、352/352），外加 16–18 个主输出。
   - 也就是说单位移位和融合这两个卖点完全靠两份 ROBDD 实现担保，正文应明说。
   - 划分由 3 s / 1.5 s 墙钟超时决定（`:596`、`:603`），所以两机结果不同。每电路求解加 DRAT 合计约 150 s，全程 1,440 s。
   - "hard carry-save cones"没有超时扫描支撑；建议改用冲突数上限并报告覆盖率曲线。
2. **两机证据不能自证机器身份。** 证书和 19 行的运行日志里没有主机、平台或时间戳，机器身份只存在于目录名和手工组装的 `proof_provenance.json`。逐批 CNF/DRAT 未打包（正文已承认）。
3. **对照流程不是 DAC 2019 的 MC 流程。** 驱动用的是 4-cut `xag_npn_resynthesis<xag_complete>` 加 resub（8 / 150 / 2），不是 6-cut 的 `xag_minmc_resynthesis` 数据库。AND 零变化说明它对结果没有施加任何压力。
4. **C++ 的独立性在实现层，不在规格层。** 参考电路的检查点是照 v4 结构定制的（T1m1、T1iv4m1），28 位阈值和 Fixed-IV 输出置换 `{96,64,160,161}` 与 Python 同源，自测只锚定 "abc"。
5. **R1 遗留未动。** 108,535 节点的 resub 后网表仍未认证，头条 G 不是局部最小；`y133` INCOMPLETE 根因仍未定位。

**P2：打磨**
- `mockturtle_xag_resub_benchmark.json` 残留 `sim1024_equiv` 和 `after_resub1` 旧字段，`seconds` 与 converged 报告完全相同。
- +3 AND 的基线差没有拆解；消融只有一种顺序。
- 摘要仍过密；附录 B 的 AES/GF/Keccak 组合仍在稀释主线。

**我做了和没做的：** manifest 214/214 哈希吻合，检查器、C++ 源码和四份证书的哈希与 provenance 一致，表 1、表 3 的全部算术已复核。没有编译，没有运行 Kissat、drat-trim、任一验证器、mockturtle 或 `--ablation`，没有重建 PDF。`reviews/fable_cic_r2.md` 仍是 0 字节占位文件，我按只读约束没有写入。`.claude/todo.md` 不存在。
