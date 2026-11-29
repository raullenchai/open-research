**Round-4 终审：`crypto_circuit_minimization` v5（`acc044b`，tag `crypto-circuit-minimization-v5`，与 `origin/main` 同步）**

## 1. 评分与结论

| 目标 | R3 → R4 | 结论 |
|---|---|---|
| ePrint / arXiv | 8.5 → **9.0 / 10** | **GO**：没有阻塞项，现在就可以上传 |
| TCHES / CiC | 5.5 → **6.0 / 10** | **NO-GO**：验证部分已达标，卡在新颖性，增量仍是 43/47 个 AND，相对哈希后的 NIST 只领先 397/303 |

R3 的 B1（`poly19` 支配披露）、B2（`drat-trim`、Yosys 引用）、B3（正文写入 tag v5）、B7（误导字段）都已修好。30 个引用键全部有定义，`main.log` 没有 undefined。

## 2. v5 审计

**10/10 DRAT 声明：属实。** 我从 10 份打包证书逐批重新计数：
- **批次数**：137+137+139+139+140+137+137+300+300+30 = **1,596**，全部是 `UNSAT`，`cnf_audit` 和 `drat_checked` 均为真。
- **义务数**：合计 **203,890**，其中 SHA 七份 123,250，Keccak 两份各 38,400，Ascon 3,840。
- **检查器哈希**：`src/formal_equiv_cec.py` 实际哈希是 `64e1acf8…dd953`，与 10 份证书、`proof_provenance.json` 和正文一致。
- **其他**：10 份的割点拒绝数都是 0，电路文件哈希都与证书相符，`drat-trim` 哈希统一为 `f58f63b0…`，Python 3.9.6。

**mockturtle 数字：属实。** 22,296 / 21,899 / 22,573 / 22,270 在 JSON、`evidence.json`（文件哈希 `046fd736…` 相符）、表 6 和正文四处一致。397/303 的差值算术正确，22,573 确实等于 Bristol 的计数。

**不一致与过度表述（都不阻塞 ePrint）：**
- **C1（建议改一句）：** 第 116 行的 "443/486 和 315/362"（91%/87%）仍以未哈希的 NIST 为分母。你自己的 XAG 对照表明其中 89/59 个 AND 靠结构哈希就能消掉，审稿人会抓这一点；补一句 "相对哈希后的 NIST 为 397/303" 即可。
- **C2（复现性缺口）：** mockturtle 的驱动源码没有打包，报告里也没有 mockturtle 的 commit 或版本。"1,024 向量" 只出现在 `evidence.json` 的说明文字里，报告字段只有 `sim64_equiv`，读者无法从文件推出向量数。
- **C3（措辞）：** "203,890 UNSAT obligations" 只出现在 commit message，正文没有。如果要写进正文，需说明求解器实际返回的是 1,596 个 UNSAT，且 SHA 的 123,250 条依赖 DRAT 不覆盖的 ROBDD 引理；只有 Keccak/Ascon 的 80,640 条是纯 SAT+DRAT。正文现有的信任边界表述是准确的。
- **C4（基线偏弱）：** "XAG-native MC baseline" 实际只是 4-cut NPN 重写，没有 `xag_resub` 或 6-cut 数据库。正文已经限定范围，但摘要里 "no further AND savings" 容易被读成更强的结论。
- **C5（遗留）：** DRAT 证明文件仍未打包（R3 的 B5），只有每批哈希。摘要里的 "now have" 是版本史口吻，`testa2020` 只有 URL 没有 DOI。

## 3. 停止还是继续算力

**建议：停。** 已到边际收益递减，直接上传 ePrint/arXiv。逐项看：

- **`y133`（111,216 G）：不值得。** 修好只是把总门数从 111,357 降到 111,216（0.13%），不动 AND 头条数字，正文也已如实披露。
- **CUDD/BuDDy 独立 ROBDD 验证：对 ePrint 无增益。** 它是 TCHES 信任基础上唯一真实的缺口，但 TCHES 的瓶颈是新颖性，补上也过不了线。
- **`xag_resub` 或 6-cut：唯一有信息量的任务，但不要为了上传去跑。** 在 M4 上大概几分钟到几十分钟（估计）。若仍是 0 增益，只是把 C4 的措辞加固；若把 NIST 压到 21,899 以下，头条结论要改。如果你将来打算投 TCHES，这是第一个该跑的；对 ePrint 而言，现有的范围限定已经诚实。
- **NIST PR 准备：** 这是文书工作，等 ePrint 编号出来再做。

**上传前可选的零算力修改（约 10 分钟）：** C1 加一句，C2 把驱动源码和 mockturtle commit 放进包。两者都不改就上传也可以。

**我没有做的事：** 没有重跑 SAT/BDD/DRAT 重放、ABC 或 mockturtle，没有联网核对参考文献，没有重新生成 `metrics.tex` 或 PDF。`reviews/fable_paper_r4.md` 是 0 字节的未跟踪文件，我没有写入。`.claude/todo.md` 不存在，没有待处理 todo。
